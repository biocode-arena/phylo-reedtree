# Design card: reedtree (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.526 | 0.786 |
| raxml-ng-fast | 0.549 | 0.571 |
| veryfasttree | 0.526 | 0.786 |
| iqtree-fast | 0.750 | 0.857 |
| veryfasttree-cuda | 0.526 | 0.786 |

iqtree-fast explains the largest share of this tool's components alone (0.857).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.095.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| substitution_model | The default protein branch uses a twenty-state reversible model with all exchangeabilities equal and stationary frequencies estimated from the current alignment. | no family/method fits: the amino-acid family contains only a fixed empirical matrix learned beforehand from many alignments, whereas this model uses equal exchangeabilities and alignment-derived frequencies; the general reversible and restricted-model methods belong to the nucleotide family. The frequency-estimation choice is mapped separately. |
| parameter_optimisation | DNA exchangeabilities and gamma shape are fitted one coordinate at a time by golden-section searches on log-parameter intervals, using full-tree likelihood evaluations. | no family/method fits: the univariate family fits, but it offers only Newton-Raphson and Brent search; pure golden-section interval reduction is neither derivative-based Newton iteration nor the Brent method. Brent's description broadly overlaps derivative-free bracketing, but using that named method would assert an optimiser not reported in the extraction; an unlisted variant cannot supply a missing method. |

Slots in which the mapping found no component: model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 163 anchors checked against the source.
- Mapper: gpt-6.1, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
