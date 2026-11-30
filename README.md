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

Held-out predictions contain real genetic signal, but the largest observed values are systematically underestimated.

![Measured and predicted Brix distributions](assets/figures/05_brix_distributions.svg)

Across three breeding panels, predicted distributions are substantially narrower than the observed distributions.

![Model correlation heatmap](assets/figures/06_model_correlations.svg)

Pearson and Spearman correlations describe numerical association and ranking performance, respectively. All results shown are exploratory within-population evaluations.

![Extreme-value prediction bias](assets/figures/07_extreme_bias.svg)

The upper-tail bias motivates investigation of rare alleles, genetic interactions, model shrinkage, and environmental variation. It does not establish which explanation is correct.

## Breeding candidate selection

![Equal-budget top-decile recovery](assets/figures/08_top_decile_recovery.svg)

Under the Phase 2 environment-adjusted evaluation, the best shown configurations recovered 57 of 116 high-Brix candidates, compared with approximately 12 expected under random selection. This is a retrospective discovery benchmark, not a prospective breeding outcome.

![Paired-parent model comparison](assets/figures/09_paired_parent_models.svg)

The Phase 3 paired experiment holds out both inbred and hybrid outcomes together. It evaluates a different population from Phase 2, so the results are not a directly comparable progression.

## Research design and current status

- **Data:** public tomato genotype, phenotype, pedigree, linkage-map and functional-allele resources.
- **Models:** genomic ridge, tree-based regression, chromosome-region kernels, multitrait models, and targeted epistasis.
- **Evaluation:** phenotype-blind genetic similarity groups, grouped held-out folds, nested tuning where implemented, and equal-budget candidate selection. Similarity groups are not necessarily documented pedigree families.
- **Breeding:** investigate complementary natural alleles and practical inheritance routes; validate proposed crosses through conventional breeding.

The Phase 1 report described 5,109 matched Brix measurements across eight benchmarks and 3,172 study-and-material IDs. These are not necessarily distinct biological accessions. The largest observed Brix in those benchmarks was 14.2° from a single line observation.

**Not established:** independent whole-study generalization, reliable extreme-Brix prediction, causal regional interactions, or a 20° Brix tomato. Previously inspected populations are exploratory, not untouched confirmation.

## Code and methodology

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
