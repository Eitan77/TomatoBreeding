# TomatoBreeding

**Computational genetics for exceptional tomatoes.** An independent research project exploring natural genetic variation, genomic prediction, and conventional crossbreeding. Our initial objective is exceptional soluble solids (°Brix), with an aspirational target of 20° Brix—not a demonstrated result.

## Natural genetic variants and sweetness

![Natural genetic variants versus measured Brix](assets/figures/01_gene_vs_brix.svg)

The distributions show real measured accessions grouped by their allele calls. LIN5 SNP2458 has a raw Pearson correlation of 0.71 with Brix in the analyzed panel; after centering within broad taxonomic groups, this drops to 0.41. This is a useful genetic lead, not a causal effect estimate.

## Genetic discovery

![Regional genetic combinations versus Brix](assets/figures/02_genetic_combinations.svg)

Several combinations of donor chromosome regions have elevated measured Brix. The strongest plotted double-carrier group averaged 9.91° versus 6.68° for the group carrying neither region. The double-carrier group has only eight lines, so independent validation is essential.

![Genome-wide marker correlations](assets/figures/03_genome_wide_correlations.svg)

An exploratory scan of 6,778 callable genetic markers in 1,127 D03 inbred lines. The plot summarizes the minimum and maximum marker correlation per 5 cM bin, not confidence intervals or GWAS significance.

## Genomic prediction

![Measured versus predicted Brix](assets/figures/04_prediction_accuracy.svg)

Held-out predictions contain useful genetic signal. The highest observed values are underestimated, but that is not by itself a calibration failure: the model has limited examples at those extremes, and conditioning on observed outcomes induces regression toward the mean.

![Measured and predicted Brix distributions](assets/figures/05_brix_distributions.svg)

Across three breeding panels, predicted distributions are substantially narrower than the observed distributions.

![Model correlation heatmap](assets/figures/06_model_correlations.svg)

Pearson and Spearman correlations describe numerical association and ranking performance, respectively. All results shown are exploratory within-population evaluations.

![Extreme-value prediction bias](assets/figures/07_extreme_bias.svg)

The upper-tail residual plot is descriptive, not a calibration test. It does not establish rare genetic interactions or poor calibration.

## Breeding candidate selection

![Equal-budget top-decile recovery](assets/figures/08_top_decile_recovery.svg)

Under the Phase 2 environment-adjusted evaluation, the best shown configurations recovered 57 of 116 high-Brix candidates, compared with approximately 12 expected under random selection. This is a retrospective discovery benchmark, not a prospective breeding outcome.

![Paired-parent model comparison](assets/figures/09_paired_parent_models.svg)

The Phase 3 paired experiment holds out both inbred and hybrid outcomes together. It evaluates a different population from Phase 2, so the results are not a directly comparable progression.

## Phase 5 — Calibration and data integrity

![Prediction calibration by conditioning set](assets/figures/10_calibration.svg)

The highest-predicted decile averaged **8.37° measured versus 8.22° predicted**. Only one test observation exceeded its training-fold maximum. Omitting the 14.2° label from training changed the fixed SNP ridge predictions by only 0.044° on average.

| Model | Held-out MAE | Top-decile recall |
|---|---:|---:|
| Population mean | 1.166° | 10.3% expected |
| XGBoost | 0.995° | 41.9% |
| SNP ridge | 1.035° | 49.1% |
| Chromosome-balanced ridge | 1.035° | 48.3% |

In 300 within-genetic-group label permutations, median recall was 10.4%; no permutation exceeded the real SNP ridge selection differential. This supports useful genetic signal within D03, not causal inference or independent generalization.

[Phase 5 audit and results](research/brix_phase5/RESULTS.md)

## Phase 6 — Stable sweetness and environmental response

![Environment variation](assets/figures/11_environment_variation.svg)

The MAGIC data include 2,124 matched Brix observations from 273 lines across nine environments. All 2,133 archived source-derived Brix cells reconcile with the normalized data, including the nine observations without matched genotypes. The variance partition is descriptive, not an estimate of heritability.

![Unseen-environment prediction error](assets/figures/12_environment_transfer.svg)

Genetic predictions of stable environment-adjusted line sweetness achieved 0.481° MAE, mean within-fold Spearman 0.457 and 40% top-decile recall. These line effects are not additive offspring breeding values.

In 210 paired lines, the higher-salinity trial was associated with +1.94° Brix and smaller fruit (17.60 versus 23.33 g). The median Brix × fresh-mass ratio was 0.944; this crude proxy is not a direct measure of sugar content. The next breeding objective is stable sweetness and sugar accumulation, rather than concentration alone.

[Phase 6 environment-aware results](research/brix_phase6/RESULTS.md)

## Phases 8–13 — Virtual breeding and genetic complementarity

Screened 634,501 possible parental pairs and simulated 196,608 F2 genotype draws across two experiments. Among eight shortlisted families, p-460-1 × p-850-1 had the strongest median upper-tail additive score after excluding both parental genetic groups. These are unvalidated screening scores, not offspring Brix forecasts. Seed availability remains unconfirmed.

[Research findings and limitations](research/brix_phase8/RESULTS.md) · [Exact Mendelian stacking optimizer](research/brix_phase8/stack_design.py)

## Research design and current status

- **Data:** public tomato genotype, phenotype, pedigree, linkage-map and functional-allele resources.
- **Models:** genomic ridge, tree-based regression, chromosome-region kernels, multitrait models, and targeted epistasis.
- **Evaluation:** phenotype-blind genetic similarity groups, grouped held-out folds, nested tuning where implemented, and equal-budget candidate selection. Similarity groups are not necessarily documented pedigree families.
- **Breeding:** investigate complementary natural alleles and practical inheritance routes; validate proposed crosses through conventional breeding.

The Phase 1 report described 5,109 matched Brix measurements across eight benchmarks and 3,172 study-and-material IDs. These are not necessarily distinct biological accessions. The largest observed Brix in those benchmarks was 14.2° from a single line observation.

**Not established:** independent whole-study generalization, reliable extreme-Brix prediction, causal regional interactions, or a 20° Brix tomato. Previously inspected populations are exploratory, not untouched confirmation.

## Code and methodology

- Phase 5: [audit](research/brix_phase5/audit.py), [negative controls](research/brix_phase5/controls.py), [report](research/brix_phase5/RESULTS.md)
- Phase 6: [data loader](research/brix_phase6/load.py), [environment models](research/brix_phase6/run.py), [founder models](research/brix_phase6/founder.py), [fruit mass audit](research/brix_phase6/weight.py), [report](research/brix_phase6/RESULTS.md)

- [Paired-parent genomic prediction experiment](research/brix_phase3/paired.py)
- [Paired-parent results and reproduction instructions](research/brix_phase3/RESULTS.md)
- [Supported regional interaction experiment](research/brix_phase4/interactions.py)
- [Python dependencies](requirements.txt)

The full scientific datasets remain local. This public repository contains research code and aggregate visualizations; underlying data licenses remain with the original sources. The vector charts use aggregated bins where noted to avoid publishing individual accession-level records.

## Selected scientific foundations

- [Torgeman et al. — tomato epistatic QTLs and breeding population](https://doi.org/10.5061/dryad.08kprr55x)
- [STP1 natural variation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10028405/)
- [LIN5 natural variation](https://pmc.ncbi.nlm.nih.gov/articles/PMC11606417/)
- [SlCDPK27 and sugar accumulation](https://www.nature.com/articles/s41586-024-08186-2)
- [Genomic prediction and simulated tomato crossing](https://doi.org/10.1038/srep19454)

No gene editing or commercialization is part of this project.
