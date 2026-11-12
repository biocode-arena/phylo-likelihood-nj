# Design card: likelihood-nj (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.356 | 0.800 |
| raxml-ng-fast | 0.286 | 0.400 |
| veryfasttree | 0.356 | 0.800 |
| iqtree-fast | 0.471 | 0.800 |
| veryfasttree-cuda | 0.356 | 0.800 |

fasttree, veryfasttree, iqtree-fast and veryfasttree-cuda explain the largest share of this tool's components alone (0.800).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.405.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| substitution_model | For protein, a twenty-state reversible generator combines a residue-group baseline with nearby-pair mismatch estimates from the current alignment, rather than using a previously fitted empirical protein matrix. | No family/method fits: empirical_amino_acid_matrix requires a fixed matrix estimated beforehand from many alignments, while general_time_reversible belongs to the four-state nucleotide family. Using an unlisted empirical-matrix variant would violate the method description. |
| rate_heterogeneity | Every likelihood site is evaluated under the same four hard-coded positive rate multipliers with equal weights, with neither rates nor weights fitted. | No family/method fits: the extraction establishes no gamma-distribution derivation for the hard-coded values, free_rate requires free rates and weights, and per_site_rate_categories assigns one category to each site instead of integrating all categories. The gamma identifier alone cannot establish discrete_gamma, including its unlisted variant. |
| likelihood_evaluation | The distance NNI phase ranks quartet splits by sums of mean pairwise distances between small leaf samples from the four incident components, while leaving branch lengths attached to edges. | No family/method fits: this substitute score is not the total branch length of a tree with least-squares-fitted branches required by minimum_evolution, and it is not a likelihood. Quartet assembly concerns building a starting tree from quartet topologies, whereas this score ranks moves on an existing tree. |
| parameter_optimisation | For data sizes that enable branch optimization, each edge selects the best local score from a finite set of lengths derived from its current length and fixed candidates, with all selected lengths installed together before rebuilding messages. | No family/method fits: this finite candidate search neither brackets and refines an optimum as Brent search does nor uses derivatives as Newton-Raphson or quasi-Newton methods do. Branch passes surrounding NNI are not alternating_rounds over branch and model-parameter blocks, since the model parameters remain fixed. |

Slots in which the mapping found no component: rate_heterogeneity, parameter_optimisation, model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 191 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
