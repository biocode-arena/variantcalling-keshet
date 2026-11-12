# Design card: keshet (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.629 | 0.750 |
| clair3 | 0.392 | 0.625 |
| deepvariant | 0.500 | 0.625 |
| gatk | 0.378 | 0.625 |
| freebayes | 0.500 | 0.625 |

bcftools explains the largest share of this tool's components alone (0.750).

## Outside the library

RUS is 0.125: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.100; counting them as unexplained gives 0.500.

The reference tools score 0.083 to 0.333 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.125, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| genotype_model | `genotype_model/rule_based_genotyping/allele_fraction_rule/unlisted` | published_in_field | VarScan calls variants from thresholds for coverage, supporting reads, base quality and variant allele frequency (Koboldt et al. 2009); the manual lists minimum coverage, minimum supporting reads, minimum variant allele frequency and a p-value cut-off. | keshet.cpp:618-624; keshet.cpp:621-621; keshet.cpp:641-641; keshet.cpp:643-643; keshet.cpp:644-644; keshet.cpp:646-646 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_likelihood | SNP observations contribute count-weighted log base weights from a platform-wide constant error rate, independent of individual base and mapping qualities after admission. | No family/method fits: base_quality_error_model explicitly derives observation errors from Phred base and mapping qualities, whereas this model uses a platform-wide constant. Its independent count contributions do not justify that method's independent_observations variant. It also lacks whole-read alignment likelihoods and a context-dependent indel error model. |
| read_and_base_quality | On the default ONT data branch, an anchor-wide counter suppresses the first two eligible normalized indel observations across all alleles before support accumulation. | No family/method fits: this changes which observations enter evidence by arrival order, rather than by alignment quality or by thinning to a maximum depth. It is not a candidate allele-support threshold because suppressed events never enter allele counts. |
| candidate_discovery | A top SNP alternate or candidate indel is rejected by a fixed minor-strand support-fraction rule before genotyping. | No family/method fits this distinct strand-balance gate: candidate allele_count_and_fraction_threshold describes total allele support or fraction of depth, not its strand distribution. The variant_filtering nodes apply after genotyping, and strand_and_position_bias_tests additionally requires a statistical test, which is absent. |

Slots in which the mapping found no component: local_haplotype_construction, read_likelihood, phasing, variant_filtering.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 190 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
