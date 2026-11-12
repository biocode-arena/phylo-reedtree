# treebuild: maximum-likelihood tree search (NOTES)

Entry point: `run.sh <msa.fasta> <out.nwk> <threads>`. `build.sh` compiles
`src/treebuild.cpp` into `treebuild_bin` (C++17, OpenMP, no external libraries).
`run.sh` calls `build.sh` if the binary is missing. No GPU is used.

## Algorithm

1. **Input.** FASTA is read, sequence names are truncated at the first
   whitespace. The alphabet is DNA when at least 90% of characters are
   ACGTUN and gap symbols, otherwise amino acids (20 states). Gaps and
   ambiguity codes are treated as missing data (all states allowed at the tip).
2. **Pattern compression.** Identical alignment columns are merged, and the
   weights are kept per pattern.
3. **Starting tree.** Pairwise distances use only columns where both
   sequences are known: Jukes-Cantor (DNA) or the Poisson correction (protein).
   The tree is built with neighbour joining (Saitou & Nei 1987), O(n^3), with
   the Q-criterion search parallelised over rows.
4. **Model.** DNA: GTR (5 free exchangeabilities, GT fixed at 1) with
   empirical base frequencies. Protein: Poisson + empirical frequencies
   (all exchangeabilities equal). Both use discrete-gamma rate heterogeneity
   (mean method, Yang 1994) with K = 4 categories. K is reduced to 2 or 1 only
   when the conditional-likelihood buffers would exceed about 14 GB.
   Gamma and GTR parameters are optimised by golden-section search on the full
   log-likelihood, at the start and then every third round.
5. **Likelihood.** Felsenstein pruning (1981) on a tree rooted at a
   trifurcation. Each node stores down-messages, messages to the parent, outside
   messages and their transforms, with per-pattern log scaling. The root
   log-likelihood is re-evaluated after each pass. Eigen-decomposition uses
   Jacobi rotations on the symmetrised rate matrix.
6. **Branch lengths.** Each edge is optimised by Newton iterations on
   log-likelihood using the spectral form
   L(t) = sum_m c_m exp(lambda_m r_k t), with a step-halving safeguard. Edges
   are optimised in parallel from a consistent snapshot of messages.
7. **Topology search.** Batched NNI. For each internal edge, both alternative
   quartet topologies are scored with the exact quartet likelihood and the
   internal branch length is re-optimised. Edges are evaluated in parallel.
   Moves whose touched node sets do not overlap are applied together, then a
   full pass checks the log-likelihood. If it fell, the best single move is
   tried alone, and the search stops if that also fails.
8. **Stopping.** Rounds of branch-length optimisation followed by NNI continue
   until no move is accepted, or until a soft time limit (5400 s for up to 2000
   taxa, 30000 s otherwise).
9. **Output.** Unrooted Newick with branch lengths (root trifurcation), all
   input names, lengths printed with 8 significant digits.

## Known limitations (honest)

- **No SPR.** Moves are NNI only. On one simulation the NNI result reaches
  the same likelihood as a search started from the true tree (see above), so
  the gap to SPR-based tools is unmeasured on hard, deep-divergence data. Exact SPR needs complete recomputation of
  the outside messages for every pruned subtree, which is O(n) full passes
  per round and is too slow for the large sets. Accuracy is therefore lower
  than IQ-TREE or RAxML, which use SPR.
- **Protein model is Poisson + F, not LG.** I could not obtain the LG
  exchangeability table in a verifiable form, so I did not write one from
  memory. The protein results should be expected to trail LG-based tools.
- **Memory.** Four float buffers of size N x patterns x K x S are allocated.
  For a very large amino-acid alignment, K is reduced to fit the budget,
  which costs some rate-heterogeneity accuracy.
- **Gap handling.** Gaps are missing data. There is no gap-aware likelihood.
- **Starting tree.** Plain NJ, not BIONJ, with no parsimony start.

## Research references consulted

- Felsenstein J. (1981) Evolutionary trees from DNA sequences: a maximum
  likelihood approach. J Mol Evol. (pruning algorithm)
- Saitou N., Nei M. (1987) The neighbor-joining method. Mol Biol Evol.
- Yang Z. (1994) Maximum likelihood phylogenetic estimation from DNA sequences
  with variable rates over sites. J Mol Evol. (discrete gamma, mean method)
- Price M.N., Dehal P.S., Arkin A.P. (2010) FastTree 2. PLoS One. (NNI-style
  local search with approximate likelihoods; no code reused)
- Le S., Gascuel O. (2008) An improved general amino acid replacement matrix.
  Mol Biol Evol. (LG; reference only, the table is not included)
- No code from any phylogenetics program was copied or linked.

## Commands run (agent-mode development)

```
cd treebuild && ./build.sh
./run.sh ../dev/mini/msa.fasta scratch/mini.nwk 8
```

Development checks, all outside the tool directory and not part of the submission:

```
python3 scratch/sim.py 500 800 1 scratch/sim/s500       # self-made DNA test data
python3 scratch/sim.py 2000 1000 2 scratch/sim/s2000
python3 scratch/sim.py 10000 500 3 scratch/sim/s10k
# self-made Poisson+F protein test data: 300 taxa, 600 columns
./run.sh scratch/sim/s500.fasta scratch/sim/s500.nwk 8
./run.sh scratch/sim/aa300.fasta scratch/sim/aa300.nwk 8
python3 scratch/rf.py <true.nwk> <est.nwk>               # local normalised RF
TB_CHECK=1 ./treebuild_bin ...   # debug: edge-wise lnL equals root lnL (checked)
```

Results (normalised RF, lower is better):

- dev/mini (60 taxa, 800 columns): nRF = 0.088 (10 splits)
- simulated DNA 500 taxa / 800 columns: nRF = 0.068
- simulated protein 300 taxa / 600 columns: nRF = 0.034
- simulated DNA 2000 taxa / 1000 columns: nRF = 0.060 (66 s)

Search-adequacy check (dev only): starting the same search from the true
simulated 500-taxon tree gives a final lnL of -208677.4, against -208673.8 from
the NJ start. The NJ-start search therefore reaches a likelihood at least as
high as the true tree, so the remaining RF error comes from estimation, not
from the NNI search. This is one simulation only and is not a general claim.

Timings at 8 threads on the shared, heavily loaded node (load average above
90 to 135) were about 4 s (60 taxa), 14 s (500 taxa), and 60 s (2000 taxa, 1000
columns). The 10000-taxon run is still being measured.
