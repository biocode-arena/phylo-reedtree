// treebuild: maximum-likelihood tree search from scratch.
//   start : neighbour joining on JC / Poisson corrected distances
//   model : GTR (DNA) or Poisson+F (protein) with discrete gamma (4 categories)
//   likelihood : Felsenstein pruning on site patterns, per-pattern log scaling
//   search: Newton branch-length optimisation, batched parallel NNI with
//           exact quartet likelihoods, full re-evaluation after each batch.
#include <omp.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

static int K = 4;        // discrete gamma categories (reduced for very large alignments)
static int S = 4;        // character states (4 DNA, 20 protein)
static int KS = 0;       // K*S
static int NT = 0;       // number of taxa
static int P = 0;        // number of site patterns
static int N = 0;        // number of nodes (leaves 0..NT-1, internal NT..N-1, root = N-1)
static int ROOT = -1;

static vector<string> names;
static vector<double> wpat;  // pattern weights
static vector<uint8_t> tip;  // NT x P state codes, S = unknown

// rooted tree (root has 3 children, every other internal node 2)
static vector<int> par, nch;
static vector<array<int, 3>> ch;
static vector<double> tl;  // branch length to parent

// conditional likelihood buffers, index ((node*P)+pattern)*KS + k*S + s
static vector<float> DN, MG, GO, UM;
static vector<double> SDN, SGO;  // log scale per node x pattern

// model
static vector<double> pim, sp, isp, lam, W;  // W: S x S, column m = eigenvector m
static vector<double> rateP(10, 1.0);        // DNA: AC AG AT CG CT (GT = 1)
static vector<double> rk(K, 1.0);            // gamma category rates
static double alpha = 1.0;

static chrono::steady_clock::time_point T0;
static double now_s() { return chrono::duration<double>(chrono::steady_clock::now() - T0).count(); }

// ---------------------------------------------------------------- linear algebra
static void jacobi(vector<double> a, int n, vector<double>& d, vector<double>& v) {
  v.assign((size_t)n * n, 0.0);
  for (int i = 0; i < n; i++) v[i * n + i] = 1.0;
  for (int sweep = 0; sweep < 100; sweep++) {
    double off = 0;
    for (int p = 0; p < n; p++)
      for (int q = p + 1; q < n; q++) off += a[p * n + q] * a[p * n + q];
    if (off < 1e-26) break;
    for (int p = 0; p < n; p++)
      for (int q = p + 1; q < n; q++) {
        double apq = a[p * n + q];
        if (fabs(apq) < 1e-300) continue;
        double app = a[p * n + p], aqq = a[q * n + q];
        double theta = (aqq - app) / (2 * apq);
        double t = (theta >= 0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1));
        double c = 1 / sqrt(t * t + 1), s = t * c;
        for (int k = 0; k < n; k++) {
          double akp = a[k * n + p], akq = a[k * n + q];
          a[k * n + p] = c * akp - s * akq;
          a[k * n + q] = s * akp + c * akq;
        }
        for (int k = 0; k < n; k++) {
          double apk = a[p * n + k], aqk = a[q * n + k];
          a[p * n + k] = c * apk - s * aqk;
          a[q * n + k] = s * apk + c * aqk;
        }
        for (int k = 0; k < n; k++) {
          double vkp = v[k * n + p], vkq = v[k * n + q];
          v[k * n + p] = c * vkp - s * vkq;
          v[k * n + q] = s * vkp + c * vkq;
        }
      }
  }
  d.resize(n);
  for (int i = 0; i < n; i++) d[i] = a[i * n + i];
}

// regularised lower incomplete gamma P(a, x)
static double gammaP(double a, double x) {
  if (x <= 0) return 0;
  if (std::isinf(x)) return 1;
  double gln = lgamma(a);
  if (x < a + 1) {
    double ap = a, sum = 1.0 / a, del = sum;
    for (int n = 0; n < 2000; n++) {
      ap += 1;
      del *= x / ap;
      sum += del;
      if (fabs(del) < fabs(sum) * 1e-15) break;
    }
    return sum * exp(-x + a * log(x) - gln);
  }
  double b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
  for (int i = 1; i < 2000; i++) {
    double an = -i * (i - a);
    b += 2;
    d = an * d + b;
    if (fabs(d) < 1e-300) d = 1e-300;
    c = b + an / c;
    if (fabs(c) < 1e-300) c = 1e-300;
    d = 1 / d;
    double del = d * c;
    h *= del;
    if (fabs(del - 1) < 1e-15) break;
  }
  return 1 - exp(-x + a * log(x) - gln) * h;
}

// discrete gamma (mean-1, shape=rate=alpha), category means (Yang 1994)
static void gammaRates() {
  vector<double> y(K + 1);
  y[0] = 0;
  y[K] = INFINITY;
  for (int i = 1; i < K; i++) {
    double p = (double)i / K, lo = 0, hi = std::max(10.0, 10 * alpha);
    while (gammaP(alpha, hi) < p) hi *= 2;
    for (int it = 0; it < 200; it++) {
      double mid = 0.5 * (lo + hi);
      if (gammaP(alpha, mid) < p) lo = mid; else hi = mid;
    }
    y[i] = 0.5 * (lo + hi);
  }
  for (int k = 0; k < K; k++) {
    double a1 = gammaP(alpha + 1, y[k + 1]), a0 = gammaP(alpha + 1, y[k]);
    rk[k] = K * (a1 - a0);
  }
}

// builds the reversible model from pim and the exchangeabilities in rateP
static void setModel() {
  vector<double> R(S * S, 1.0);
  if (S == 4) {
    int idx[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    for (int q = 0; q < 6; q++) {
      double v = q < 5 ? rateP[q] : 1.0;
      R[idx[q][0] * S + idx[q][1]] = R[idx[q][1] * S + idx[q][0]] = v;
    }
  }
  vector<double> Q(S * S, 0.0);
  for (int i = 0; i < S; i++)
    for (int j = 0; j < S; j++)
      if (i != j) Q[i * S + j] = R[i * S + j] * pim[j];
  for (int i = 0; i < S; i++) {
    double r = 0;
    for (int j = 0; j < S; j++) if (j != i) r += Q[i * S + j];
    Q[i * S + i] = -r;
  }
  double mu = 0;
  for (int i = 0; i < S; i++) mu -= pim[i] * Q[i * S + i];
  for (auto& q : Q) q /= mu;
  sp.resize(S);
  isp.resize(S);
  for (int i = 0; i < S; i++) {
    sp[i] = sqrt(pim[i]);
    isp[i] = 1 / sp[i];
  }
  vector<double> M(S * S);
  for (int i = 0; i < S; i++)
    for (int j = 0; j < S; j++) M[i * S + j] = 0.5 * (sp[i] * Q[i * S + j] / sp[j] + sp[j] * Q[j * S + i] / sp[i]);
  jacobi(M, S, lam, W);
  gammaRates();
}

// Pk[k][s][s2] = P(s -> s2) for branch length t and category k
static void transMat(double t, double* Pk) {
  double ex[32];
  for (int k = 0; k < K; k++) {
    for (int m = 0; m < S; m++) ex[m] = exp(lam[m] * rk[k] * t);
    for (int s = 0; s < S; s++)
      for (int s2 = 0; s2 < S; s2++) {
        double v = 0;
        for (int m = 0; m < S; m++) v += W[s * S + m] * ex[m] * W[s2 * S + m];
        Pk[(k * S + s) * S + s2] = isp[s] * v * sp[s2];
      }
  }
}

// ---------------------------------------------------------------- likelihood
static inline size_t cidx(int x, int p) { return ((size_t)x * P + p) * KS; }

// coefficient c[p][k][m] = a_m * b_m, a_m = sum_s sp_s A_s W_sm, b_m = sum_s sp_s B_s W_sm
// L(t) = sum_m c_m exp(lam_m r_k t) is the likelihood of the edge between A and B
static void makeCoef(const float* A, const float* B, double* cc) {
  double a[32], b[32];
  for (int p = 0; p < P; p++)
    for (int k = 0; k < K; k++) {
      const float* ap = A + (size_t)p * KS + k * S;
      const float* bp = B + (size_t)p * KS + k * S;
      for (int m = 0; m < S; m++) {
        double sa = 0, sb = 0;
        for (int s = 0; s < S; s++) {
          double w = sp[s] * W[s * S + m];
          sa += w * ap[s];
          sb += w * bp[s];
        }
        a[m] = sa;
        b[m] = sb;
      }
      double* o = cc + (size_t)p * KS + k * S;
      for (int m = 0; m < S; m++) o[m] = a[m] * b[m];
    }
}

// maximises sum_p w_p log(sum_k 1/K sum_m c exp(lam r t)) over t; returns the value
static double optT(const double* cc, double& t) {
  const double tmin = 1e-6, tmax = 15.0;
  vector<double> E(KS), ex(KS);
  auto ev = [&](double tt, double& L, double& g, double& h) {
    for (int k = 0; k < K; k++)
      for (int m = 0; m < S; m++) {
        E[k * S + m] = lam[m] * rk[k];
        ex[k * S + m] = exp(E[k * S + m] * tt);
      }
    L = 0, g = 0, h = 0;
    for (int p = 0; p < P; p++) {
      const double* c = cc + (size_t)p * KS;
      double f = 0, f1 = 0, f2 = 0;
      for (int i = 0; i < KS; i++) {
        double v = c[i] * ex[i];
        f += v;
        f1 += v * E[i];
        f2 += v * E[i] * E[i];
      }
      if (!(f > 1e-300)) f = 1e-300;
      double w = wpat[p];
      L += w * log(f / K);
      double r1 = f1 / f;
      g += w * r1;
      h += w * (f2 / f - r1 * r1);
    }
  };
  if (t < tmin) t = tmin;
  if (t > tmax) t = tmax;
  double L, g, h;
  ev(t, L, g, h);
  for (int it = 0; it < 40; it++) {
    double step = (h < -1e-12) ? -g / h : (g > 0 ? t : -0.5 * t);
    double s = step, Ln = 0, gn = 0, hn = 0, tn = t;
    int tries = 0;
    for (;; tries++) {
      tn = t + s;
      if (tn < tmin) tn = tmin;
      if (tn > tmax) tn = tmax;
      ev(tn, Ln, gn, hn);
      if (Ln >= L - 1e-10 || tries >= 25) break;
      s *= 0.5;
    }
    if (Ln < L - 1e-10) break;
    double dt = fabs(tn - t);
    t = tn;
    L = Ln;
    g = gn;
    h = hn;
    if (dt < 1e-7 * std::max(t, 1e-4)) break;
  }
  return L;
}

// Quartet likelihood across an internal edge with messages A1*A2 (one side) and B1*B2 (other side)
struct Work {
  vector<float> m1, m2;
  vector<double> cc, sc;
  vector<float> ind;
  Work() : m1((size_t)P * KS), m2((size_t)P * KS), cc((size_t)P * KS), sc(P), ind((size_t)P * KS) {}
};

static double quartetLnL(Work& w, const float* A1, const double* sA1, const float* A2, const double* sA2,
                         const float* B1, const double* sB1, const float* B2, const double* sB2, double& t) {
  double tot = 0;
  for (size_t i = 0; i < (size_t)P * KS; i++) {
    w.m1[i] = A1[i] * A2[i];
    w.m2[i] = B1[i] * B2[i];
  }
  for (int p = 0; p < P; p++) tot += wpat[p] * (sA1[p] + sA2[p] + sB1[p] + sB2[p]);
  makeCoef(w.m1.data(), w.m2.data(), w.cc.data());
  return optT(w.cc.data(), t) + tot;
}

// ---------------------------------------------------------------- pruning passes
static void nodeDn(int x) {
  int nc = nch[x];
  for (int p = 0; p < P; p++) {
    double buf[32 * 4];
    double sc = 0;
    for (int i = 0; i < KS; i++) buf[i] = 1.0;
    for (int c = 0; c < nc; c++) {
      int y = ch[x][c];
      const float* my = &MG[cidx(y, p)];
      for (int i = 0; i < KS; i++) buf[i] *= my[i];
      sc += SDN[(size_t)y * P + p];
    }
    double mx = 0;
    for (int i = 0; i < KS; i++) mx = max(mx, buf[i]);
    float* o = &DN[cidx(x, p)];
    if (mx > 0) {
      for (int i = 0; i < KS; i++) o[i] = (float)(buf[i] / mx);
      sc += log(mx);
    } else {
      for (int i = 0; i < KS; i++) o[i] = 0;
    }
    SDN[(size_t)x * P + p] = sc;
  }
}

static void nodeMG(int x) {  // message to parent from internal x, or from a leaf
  double Pk[4 * 32 * 32];
  transMat(tl[x], Pk);
  for (int p = 0; p < P; p++) {
    float* o = &MG[cidx(x, p)];
    if (x < NT) {
      int st = tip[(size_t)x * P + p];
      for (int k = 0; k < K; k++)
        for (int s = 0; s < S; s++) o[k * S + s] = st < S ? (float)Pk[(k * S + s) * S + st] : 1.0f;
    } else {
      const float* d = &DN[cidx(x, p)];
      for (int k = 0; k < K; k++)
        for (int s = 0; s < S; s++) {
          double v = 0;
          for (int s2 = 0; s2 < S; s2++) v += Pk[(k * S + s) * S + s2] * d[k * S + s2];
          o[k * S + s] = (float)v;
        }
    }
  }
  if (x < NT)
    for (int p = 0; p < P; p++) SDN[(size_t)x * P + p] = 0;
}

static void nodeGO(int x) {  // outside message of x's parent, excluding x's subtree
  int p = par[x];
  bool root = p == ROOT;
  for (int pat = 0; pat < P; pat++) {
    double buf[32 * 4];
    double sc = 0;
    if (root) {
      for (int i = 0; i < KS; i++) buf[i] = 1.0;
    } else {
      const float* u = &UM[cidx(p, pat)];
      for (int i = 0; i < KS; i++) buf[i] = u[i];
      sc = SGO[(size_t)p * P + pat];
    }
    for (int c = 0; c < nch[p]; c++) {
      int y = ch[p][c];
      if (y == x) continue;
      const float* my = &MG[cidx(y, pat)];
      for (int i = 0; i < KS; i++) buf[i] *= my[i];
      sc += SDN[(size_t)y * P + pat];
    }
    double mx = 0;
    for (int i = 0; i < KS; i++) mx = max(mx, buf[i]);
    float* o = &GO[cidx(x, pat)];
    if (mx > 0) {
      for (int i = 0; i < KS; i++) o[i] = (float)(buf[i] / mx);
      sc += log(mx);
    } else {
      for (int i = 0; i < KS; i++) o[i] = 0;
    }
    SGO[(size_t)x * P + pat] = sc;
  }
}

static void nodeUM(int x) {  // outside message of x, over x's states (includes branch x-parent)
  double Pk[4 * 32 * 32];
  transMat(tl[x], Pk);
  for (int p = 0; p < P; p++) {
    const float* g = &GO[cidx(x, p)];
    float* o = &UM[cidx(x, p)];
    for (int k = 0; k < K; k++)
      for (int s = 0; s < S; s++) {
        double v = 0;
        for (int s2 = 0; s2 < S; s2++) v += Pk[(k * S + s) * S + s2] * g[k * S + s2];
        o[k * S + s] = (float)v;
      }
  }
}

// full post-order and pre-order pass; returns log-likelihood
static double fullPass() {
  vector<int> order;
  order.reserve(N);
  vector<int> dep(N, 0);
  order.push_back(ROOT);
  for (size_t i = 0; i < order.size(); i++) {
    int x = order[i];
    for (int c = 0; c < nch[x]; c++) {
      dep[ch[x][c]] = dep[x] + 1;
      order.push_back(ch[x][c]);
    }
  }
  int maxd = 0;
  for (int x : order) maxd = max(maxd, dep[x]);
  vector<vector<int>> lev(maxd + 1);
  for (int x : order) lev[dep[x]].push_back(x);

  for (int d = maxd; d >= 1; d--) {
    const vector<int>& L = lev[d];
#pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < (int)L.size(); i++) {
      int x = L[i];
      if (x >= NT) nodeDn(x);
      nodeMG(x);
    }
  }
  nodeDn(ROOT);
  double lnL = 0;
#pragma omp parallel for reduction(+ : lnL) schedule(static)
  for (int p = 0; p < P; p++) {
    double f = 0;
    for (int k = 0; k < K; k++)
      for (int s = 0; s < S; s++) f += pim[s] * DN[cidx(ROOT, p) + k * S + s];
    f /= K;
    lnL += wpat[p] * (log(max(f, 1e-300)) + SDN[(size_t)ROOT * P + p]);
  }
  for (int d = 1; d <= maxd; d++) {
    const vector<int>& L = lev[d];
#pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < (int)L.size(); i++) {
      int x = L[i];
      nodeGO(x);
      if (x >= NT) nodeUM(x);
    }
  }
  return lnL;
}

// ---------------------------------------------------------------- branch lengths
static void branchOpt() {
#pragma omp parallel
  {
    vector<double> cc((size_t)P * KS);
    vector<float> ind((size_t)P * KS);
#pragma omp for schedule(dynamic, 8)
    for (int x = 0; x < N - 1; x++) {
      const float* A;
      if (x < NT) {
        for (int p = 0; p < P; p++) {
          int st = tip[(size_t)x * P + p];
          for (int k = 0; k < K; k++)
            for (int s = 0; s < S; s++) ind[(size_t)p * KS + k * S + s] = (st == s || st >= S) ? 1.0f : 0.0f;
        }
        A = ind.data();
      } else {
        A = &DN[cidx(x, 0)];
      }
      makeCoef(A, &GO[cidx(x, 0)], cc.data());
      double t = tl[x];
      optT(cc.data(), t);
      tl[x] = t;
    }
  }
}

// ---------------------------------------------------------------- NNI search
struct Cand {
  int v, x, y;
  double gain, tnew;
};

static void applyNNI(int v, int x, int y, double tnew) {
  int u = par[v];
  for (int i = 0; i < 2; i++)
    if (ch[v][i] == x) ch[v][i] = y;
  for (int i = 0; i < nch[u]; i++)
    if (ch[u][i] == y) ch[u][i] = x;
  par[x] = u;
  par[y] = v;
  tl[v] = tnew;
}

static double curLnL = 0;

static int nniRound(double lnLstart) {
  vector<Cand> cands;
  vector<Cand> all(N, Cand{-1, -1, -1, -1e300, 0});
#pragma omp parallel
  {
    Work w;
#pragma omp for schedule(dynamic, 8)
    for (int v = NT; v < N - 1; v++) {
      int u = par[v];
      int a = ch[v][0], b = ch[v][1];
      int c, d = -1;
      const float* Y2;
      const double* sY2;
      if (u == ROOT) {
        c = -1;
        for (int i = 0; i < 3; i++)
          if (ch[u][i] != v) {
            if (c < 0) c = ch[u][i];
            else d = ch[u][i];
          }
        Y2 = &MG[cidx(d, 0)];
        sY2 = &SDN[(size_t)d * P];
      } else {
        c = ch[u][0] == v ? ch[u][1] : ch[u][0];
        Y2 = &UM[cidx(u, 0)];
        sY2 = &SGO[(size_t)u * P];
      }
      double tc = tl[v];
      double lcur = quartetLnL(w, &MG[cidx(a, 0)], &SDN[(size_t)a * P], &MG[cidx(b, 0)], &SDN[(size_t)b * P],
                               &MG[cidx(c, 0)], &SDN[(size_t)c * P], Y2, sY2, tc);
      double t1 = tl[v];
      double l1 = quartetLnL(w, &MG[cidx(a, 0)], &SDN[(size_t)a * P], &MG[cidx(c, 0)], &SDN[(size_t)c * P],
                             &MG[cidx(b, 0)], &SDN[(size_t)b * P], Y2, sY2, t1);
      double t2 = tl[v];
      double l2 = quartetLnL(w, &MG[cidx(c, 0)], &SDN[(size_t)c * P], &MG[cidx(b, 0)], &SDN[(size_t)b * P],
                             &MG[cidx(a, 0)], &SDN[(size_t)a * P], Y2, sY2, t2);
      Cand cd{v, -1, -1, -1e300, 0};
      if (l1 - lcur > cd.gain) cd = Cand{v, b, c, l1 - lcur, t1};
      if (l2 - lcur > cd.gain) cd = Cand{v, a, c, l2 - lcur, t2};
      all[v] = cd;
    }
  }
  for (int v = NT; v < N - 1; v++)
    if (all[v].v >= 0 && all[v].gain > 0.01) cands.push_back(all[v]);
  sort(cands.begin(), cands.end(), [](const Cand& p, const Cand& q) { return p.gain > q.gain; });
  if (cands.empty()) return 0;

  // conflict-free batch
  vector<char> touched(N, 0);
  vector<Cand> batch;
  for (auto& cd : cands) {
    int v = cd.v, u = par[v];
    vector<int> nodes = {v, u, ch[v][0], ch[v][1]};
    for (int i = 0; i < nch[u]; i++) nodes.push_back(ch[u][i]);
    bool ok = true;
    for (int x : nodes)
      if (touched[x]) ok = false;
    if (!ok) continue;
    for (int x : nodes) touched[x] = 1;
    batch.push_back(cd);
  }

  auto saveCh = ch;
  auto savePar = par;
  auto saveTl = tl;
  for (auto& cd : batch) applyNNI(cd.v, cd.x, cd.y, cd.tnew);
  double l = fullPass();
  if (l > lnLstart + 1e-6) {
    curLnL = l;
    return (int)batch.size();
  }
  // revert and try the single best move
  ch = saveCh;
  par = savePar;
  tl = saveTl;
  applyNNI(cands[0].v, cands[0].x, cands[0].y, cands[0].tnew);
  l = fullPass();
  if (l > lnLstart + 1e-6) {
    curLnL = l;
    return 1;
  }
  ch = saveCh;
  par = savePar;
  tl = saveTl;
  curLnL = fullPass();
  return 0;
}

// ---------------------------------------------------------------- model optimisation
static double golden(const function<double(double)>& f, double a, double b, int iters, double& xbest) {
  const double gr = (sqrt(5.0) - 1) / 2;
  double c = b - gr * (b - a), d = a + gr * (b - a);
  double fc = f(c), fd = f(d);
  for (int i = 0; i < iters; i++) {
    if (fc > fd) {
      b = d;
      d = c;
      fd = fc;
      c = b - gr * (b - a);
      fc = f(c);
    } else {
      a = c;
      c = d;
      fc = fd;
      d = a + gr * (b - a);
      fd = f(d);
    }
  }
  xbest = fc > fd ? c : d;
  return max(fc, fd);
}

static double optimiseModel() {
  double lnL = curLnL;
  if (S == 4) {
    for (int q = 0; q < 5; q++) {
      auto f = [&](double x) {
        rateP[q] = exp(x);
        setModel();
        return fullPass();
      };
      double xb;
      double base = log(rateP[q]);
      golden(f, max(base - 3.0, log(0.02)), min(base + 3.0, log(200.0)), 14, xb);
      rateP[q] = exp(xb);
      setModel();
      lnL = fullPass();
    }
  }
  {
    auto f = [&](double x) {
      alpha = exp(x);
      setModel();
      return fullPass();
    };
    double xb;
    golden(f, log(0.05), log(50.0), 14, xb);
    alpha = exp(xb);
    setModel();
    lnL = fullPass();
  }
  curLnL = lnL;
  return lnL;
}

// ---------------------------------------------------------------- distances and NJ
static void buildNJ(vector<double>& D) {
  int n = NT;
  vector<int> slot2node(n);
  iota(slot2node.begin(), slot2node.end(), 0);
  vector<double> r(n, 0.0);
  int m = n;
  int nextId = n;
  for (int i = 0; i < m; i++) {
    double s = 0;
    for (int j = 0; j < m; j++) s += D[(size_t)i * n + j];
    r[i] = s;
  }
  while (m > 3) {
    vector<double> rowMin(m, 1e300);
    vector<int> rowArg(m, -1);
#pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < m; i++) {
      for (int j = i + 1; j < m; j++) {
        double q = (m - 2) * D[(size_t)i * n + j] - r[i] - r[j];
        if (q < rowMin[i]) {
          rowMin[i] = q;
          rowArg[i] = j;
        }
      }
    }
    int bi = -1, bj = -1;
    double best = 1e300;
    for (int i = 0; i < m; i++)
      if (rowArg[i] >= 0 && rowMin[i] < best) {
        best = rowMin[i];
        bi = i;
        bj = rowArg[i];
      }
    double dij = D[(size_t)bi * n + bj];
    double li = 0.5 * dij + (r[bi] - r[bj]) / (2.0 * (m - 2));
    double lj = dij - li;
    int u = nextId++;
    int ni = slot2node[bi], nj = slot2node[bj];
    tl[ni] = max(li, 1e-6);
    tl[nj] = max(lj, 1e-6);
    par[ni] = u;
    par[nj] = u;
    nch[u] = 2;
    ch[u] = {ni, nj, -1};
    double rsum = 0;
    for (int k = 0; k < m; k++) {
      if (k == bi || k == bj) continue;
      double dik = D[(size_t)bi * n + k], djk = D[(size_t)bj * n + k];
      double v = 0.5 * (dik + djk - dij);
      D[(size_t)bi * n + k] = v;
      D[(size_t)k * n + bi] = v;
      r[k] += v - dik - djk;
      rsum += v;
    }
    r[bi] = rsum;
    slot2node[bi] = u;
    // remove slot bj (bi < bj guaranteed by the loop order)
    int last = m - 1;
    if (bj != last) {
      for (int k = 0; k < m; k++) {
        D[(size_t)bj * n + k] = D[(size_t)last * n + k];
        D[(size_t)k * n + bj] = D[(size_t)k * n + last];
      }
      slot2node[bj] = slot2node[last];
      r[bj] = r[last];
      // fix diagonal entry of moved row
      D[(size_t)bj * n + bj] = 0;
    }
    m--;
  }
  int R = nextId++;
  ROOT = R;
  int a = slot2node[0], b = slot2node[1], c = slot2node[2];
  double d01 = D[0 * n + 1], d02 = D[0 * n + 2], d12 = D[1 * n + 2];
  tl[a] = max(0.5 * (d01 + d02 - d12), 1e-6);
  tl[b] = max(0.5 * (d01 + d12 - d02), 1e-6);
  tl[c] = max(0.5 * (d02 + d12 - d01), 1e-6);
  par[a] = par[b] = par[c] = R;
  nch[R] = 3;
  ch[R] = {a, b, c};
  par[R] = -1;
}

// ---------------------------------------------------------------- output
static void writeNode(FILE* f, int x) {
  if (x < NT) {
    fprintf(f, "%s:%.8g", names[x].c_str(), tl[x]);
    return;
  }
  fprintf(f, "(");
  for (int c = 0; c < nch[x]; c++) {
    if (c) fprintf(f, ",");
    writeNode(f, ch[x][c]);
  }
  fprintf(f, ")");
  if (x != ROOT) fprintf(f, ":%.8g", tl[x]);
}

int main(int argc, char** argv) {
  T0 = chrono::steady_clock::now();
  if (argc < 4) {
    fprintf(stderr, "usage: %s msa.fasta out.nwk threads\n", argv[0]);
    return 1;
  }
  int threads = max(1, atoi(argv[3]));
  omp_set_num_threads(threads);

  // ---- read FASTA
  vector<string> seqs;
  {
    ifstream in(argv[1]);
    string line;
    while (getline(in, line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      if (line.empty()) continue;
      if (line[0] == '>') {
        string nm = line.substr(1);
        size_t e = nm.find_first_of(" \t");
        if (e != string::npos) nm = nm.substr(0, e);
        names.push_back(nm);
        seqs.emplace_back();
      } else if (!seqs.empty()) {
        for (char ch_ : line)
          if (!isspace((unsigned char)ch_)) seqs.back() += (char)toupper((unsigned char)ch_);
      }
    }
  }
  NT = (int)names.size();
  if (NT < 3) {
    FILE* f = fopen(argv[2], "w");
    fprintf(f, "(");
    for (int i = 0; i < NT; i++) fprintf(f, "%s%s:0.1", i ? "," : "", names[i].c_str());
    fprintf(f, ");\n");
    fclose(f);
    return 0;
  }
  size_t L = seqs[0].size();
  // ---- alphabet
  size_t acgt = 0, tot = 0;
  for (auto& s : seqs)
    for (char c : s) {
      tot++;
      if (strchr("ACGTUN-.?", c)) acgt++;
    }
  bool dna = acgt >= 0.9 * tot;
  S = dna ? 4 : 20;
  KS = K * S;
  const string aa = "ARNDCQEGHILKMFPSTWYV";
  auto code = [&](char c) -> uint8_t {
    if (dna) {
      switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T':
        case 'U': return 3;
      }
      return 4;
    }
    size_t q = aa.find(c);
    return q == string::npos ? 20 : (uint8_t)q;
  };
  // ---- pattern compression
  unordered_map<string, int> pmap;
  vector<string> pkeys;
  vector<int> pcount;
  for (size_t j = 0; j < L; j++) {
    string key(NT, 0);
    for (int i = 0; i < NT; i++) key[i] = (char)code(seqs[i][j]);
    auto it = pmap.find(key);
    if (it == pmap.end()) {
      pmap.emplace(key, (int)pkeys.size());
      pkeys.push_back(key);
      pcount.push_back(1);
    } else {
      pcount[it->second]++;
    }
  }
  P = (int)pkeys.size();
  wpat.resize(P);
  tip.assign((size_t)NT * P, 0);
  for (int p = 0; p < P; p++) {
    wpat[p] = pcount[p];
    for (int i = 0; i < NT; i++) tip[(size_t)i * P + p] = (uint8_t)pkeys[p][i];
  }
  fprintf(stderr, "[treebuild] taxa=%d columns=%zu patterns=%d type=%s threads=%d\n", NT, L, P, dna ? "DNA" : "AA",
          threads);

  // ---- empirical frequencies
  pim.assign(S, 0.0);
  for (int p = 0; p < P; p++)
    for (int i = 0; i < NT; i++) {
      int st = tip[(size_t)i * P + p];
      if (st < S) pim[st] += wpat[p];
    }
  double ps = 0;
  for (double v : pim) ps += v + 1;
  for (auto& v : pim) v = (v + 1) / ps;

  // ---- distances
  vector<double> D((size_t)NT * NT, 0.0);
#pragma omp parallel for schedule(dynamic, 4)
  for (int i = 0; i < NT; i++)
    for (int j = i + 1; j < NT; j++) {
      double diff = 0, cmp = 0;
      const uint8_t* a = &tip[(size_t)i * P];
      const uint8_t* b = &tip[(size_t)j * P];
      for (int p = 0; p < P; p++)
        if (a[p] < S && b[p] < S) {
          cmp += wpat[p];
          if (a[p] != b[p]) diff += wpat[p];
        }
      double pd = cmp > 0 ? diff / cmp : 0.75;
      double d;
      if (dna) {
        double arg = 1 - 4.0 / 3.0 * pd;
        d = arg > 0 ? -0.75 * log(arg) : 3.0;
      } else {
        double arg = 1 - 20.0 / 19.0 * pd;
        d = arg > 0 ? -0.95 * log(arg) : 10.0;
      }
      D[(size_t)i * NT + j] = D[(size_t)j * NT + i] = d;
    }
  fprintf(stderr, "[treebuild] distances done %.1fs\n", now_s());

  // ---- tree containers and NJ start
  N = 2 * NT - 2;
  par.assign(N, -1);
  nch.assign(N, 0);
  ch.assign(N, {-1, -1, -1});
  tl.assign(N, 0.1);
  buildNJ(D);
  vector<double>().swap(D);
  fprintf(stderr, "[treebuild] NJ done %.1fs\n", now_s());

  // ---- model and buffers
  rateP.assign(10, 1.0);
  rateP[0] = 1.0;
  alpha = 1.0;
  setModel();
  // four conditional-likelihood arrays of N x P x K x S floats; shrink K for very large alignments
  while (K > 1 && 4.0 * N * P * K * S * sizeof(float) > 14e9) {
    K = K / 2;
    KS = K * S;
  }
  size_t bigSz = (size_t)N * P * KS;
  DN.assign(bigSz, 0.f);
  MG.assign(bigSz, 0.f);
  GO.assign(bigSz, 0.f);
  UM.assign(bigSz, 0.f);
  SDN.assign((size_t)N * P, 0.0);
  SGO.assign((size_t)N * P, 0.0);

  curLnL = fullPass();
  curLnL = fullPass();
  if (getenv("TB_CHECK")) {  // edge-wise likelihood consistency check
    vector<double> cc((size_t)P * KS);
    for (int x = 0; x < N - 1; x += max(1, N / 12)) {  // leaves have no DN buffer; sample internal + leaf edges
      makeCoef(&DN[cidx(x, 0)], &GO[cidx(x, 0)], cc.data());
      double t = tl[x];
      double lx = 0;
      for (int p = 0; p < P; p++) {
        double f = 0;
        for (int k = 0; k < K; k++)
          for (int m = 0; m < S; m++) f += cc[(size_t)p * KS + k * S + m] * exp(lam[m] * rk[k] * t);
        lx += wpat[p] * (log(f / K) + SDN[(size_t)x * P + p] + SGO[(size_t)x * P + p]);
      }
      fprintf(stderr, "[check] node %d edge lnL %.6f root lnL %.6f\n", x, lx, curLnL);
    }
  }
  double budget = NT <= 2000 ? 5400.0 : 30000.0;  // soft search time limit (s)
  double bestLnL = -1e300;
  int stale = 0;
  for (int round = 0; round < 60; round++) {
    branchOpt();
    curLnL = fullPass();
    if (round == 0 || round % 3 == 2) {
      if (S == 4 || round == 0) optimiseModel();
      branchOpt();
      curLnL = fullPass();
    }
    int moved = nniRound(curLnL);
    fprintf(stderr, "[treebuild] round %d lnL=%.4f moves=%d alpha=%.3f t=%.1fs\n", round, curLnL, moved, alpha,
            now_s());
    if (moved == 0) break;
    // stop once the likelihood has stalled: no gain above 1e-6 relative for 4 rounds
    if (curLnL > bestLnL + 1e-6 * fabs(bestLnL)) {
      bestLnL = curLnL;
      stale = 0;
    } else if (++stale >= 4) {
      break;
    }
    if (now_s() > budget) break;
  }
  branchOpt();
  curLnL = fullPass();
  fprintf(stderr, "[treebuild] final lnL=%.4f alpha=%.3f t=%.1fs\n", curLnL, alpha, now_s());

  FILE* f = fopen(argv[2], "w");
  if (!f) {
    fprintf(stderr, "cannot write %s\n", argv[2]);
    return 1;
  }
  fprintf(f, "(");
  for (int c = 0; c < 3; c++) {
    if (c) fprintf(f, ",");
    writeNode(f, ch[ROOT][c]);
  }
  fprintf(f, ");\n");
  fclose(f);
  return 0;
}
