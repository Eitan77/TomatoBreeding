# Phase 5 — Data integrity, calibration and breeding utility

Exploratory reanalysis of the existing D03 panel (not external validation). Native genotype TSVs and sample registry came from the archived clean data; phenotype labels came from the prior local seed-screen export because a standard Parquet engine was unavailable. All retained D03 line labels have one observation. Original publisher-file integrity is not established.

## Audit
1,389 genotype rows; 47 rows from nine duplicate IDs excluded; 1,127 matched lines, 7,699 markers, 5,998 distinct marker patterns, 3.363% uncalled genotypes. Duplicate patterns may reflect real linkage. Sixteen phenotype-blind Ward clusters, five grouped outer folds, three inner folds; largest cluster 512 lines. Covariate-only grouping is not pedigree independence. All fitting, scaling, screening and tuning use training data. Selection budget is 116 slots across folds, with fractional boundary ties.

## Results
| Model | MAE (°Brix) | Spearman | Top-decile recall | Selected mean Brix | ≥10° recovered (of 33) |
|---|---:|---:|---:|---:|---:|
| Training mean / random within fold | 1.166 | — | 10.3% expected | 6.815 | 3.41 expected |
| Donor-marker burden | 1.145 | 0.129 | 23.4% | 7.290 | 13 |
| Fixed XGBoost | 0.995 | 0.441 | 41.9% | 8.449 | 15 |
| Fixed SNP ridge | 1.035 | 0.398 | 49.1% | 8.446 | 19 |
| Chromosome-balanced ridge | 1.035 | 0.399 | 48.3% | 8.480 | 18 |
| Nested numeric selection | 1.029 | 0.404 | 47.5% | 8.406 | 17 |
| Nested ranking selection | — | 0.371 | 44.1% | 8.267 | 17 |

The fixed XGBoost MAE reproduces the earlier result. No robust new overall winner; fixed-model comparisons are exploratory. Selection differential is observed phenotype, not offspring genetic gain.

## Calibration and support
Top predicted decile: 8.224° predicted, 8.370° measured (113 lines). Top observed decile: 7.519° predicted, 9.764° measured (111 lines). Conditioning on the observed response is not a calibration test. Only one held-out observation exceeds its training fold maximum (14.2° versus 13.1°). There are 33 labels ≥10° and five ≥12°. Training folds contain 21–29 labels ≥10° and 3–5 ≥12°. Source methods sample ten red fruits per plant; one reported record is not necessarily one fruit.

## Negative controls
300 within-genotype-cluster phenotype permutations: median top-decile recall 10.4%, central 95% range 5.2–15.3%, versus actual SNP ridge recall 49.1%. Actual selection differential +1.630°, permutation median −0.012° (central 95% −0.331 to +0.302°). None exceeded the real differential. Exchangeability is not assured; this is not an exact causal significance test. Excluding the 14.2° label from training in the four folds where present changed other SNP ridge predictions by mean absolute 0.044° (982 predictions), maximum 0.487°, weighted MAE −0.0023°.

## Next acquisition priorities
- 2026 Texas A&M 305-accession panel: https://doi.org/10.3389/fpls.2026.1972937
- 2026 three-year panel: https://doi.org/10.1186/s12870-026-08494-x — verify overlap with D04 before treating as independent.
- 2024 353-accession panel: https://data.mendeley.com/datasets/bxcpc274fh/1 — acquire matched individual Brix labels.
- TRADITOM: https://doi.org/10.1093/hr/uhac112 and https://doi.org/10.5281/zenodo.5720772
- UNITY: https://doi.org/10.1111/tpj.16268
- D03 repeated measurements: https://doi.org/10.5061/dryad.08kprr55x

## Reproduction
Extract the native D03 genotype matrix, marker map and genotype sample registry from the clean archive into a local input directory. The prior local seed-screen CSV is required for phenotype labels. Use numpy, pandas, scipy, scikit-learn and xgboost. No new independent panel was acquired. The original-source repeatability audit is incomplete. This public report summarizes the local Phase 5 audit package; raw data are not published.
