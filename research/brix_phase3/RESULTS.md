# Paired-parent regional genomic prediction

Executed on 963 D03 inbred/testcross pairs (1,926 paired outcome labels), 7,699 native marker columns and 255 fixed genetic-map bins. Sixteen phenotype-blind similarity blocks, five outer folds (458, 126, 127, 132, 120 pairs) and three inner folds per outer split. Both outcomes of each genotype remain in the same fold. Marker selection, scaling, regional ranking, task covariance and tuning are fit on training data. Raw accession means from this particular D03 experiment are used; no independent new study or controlled irrigation validation. Grouping is transductive and not a documented pedigree split.

| Outcome | Model | MAE (Brix) | Top-decile hits / 98 | Recall | Selected mean |
|---|---|---:|---:|---:|---:|
| Inbred | Mean | 1.152 | 9.98 expected | 10.18% | 6.797 |
| Inbred | Fixed SNP ridge | 1.020 | 40 | 40.82% | 8.182 |
| Inbred | Nested SNP ridge | 1.038 | 39 | 39.80% | 8.153 |
| Inbred | Nested regional kernel (MAE) | 1.006 | 44 | 44.90% | 8.254 |
| Inbred | Nested paired multitask (MAE) | 1.028 | 40 | 40.82% | 8.198 |
| Hybrid | Mean | 0.636 | 9.98 expected | 10.18% | 6.372 |
| Hybrid | Fixed SNP ridge | 0.608 | 29 | 29.59% | 6.971 |
| Hybrid | Nested SNP ridge | 0.588 | 31 | 31.63% | 6.950 |
| Hybrid | Nested regional kernel (MAE) | 0.586 | 35 | 35.71% | 7.059 |
| Hybrid | Nested paired multitask (MAE) | 0.585 | 33 | 33.67% | 6.989 |

Top-decile budgets are computed separately per fold. The random baseline is an expectation, not a random draw. The strongest region result is exploratory and no confidence intervals or new external validation have been completed. Tail-specific tuning did not reliably improve this experiment; MAE-tuned region models ranked better. The region weighting is learned association, not causal identification. Do not use these results to claim 20-degree Brix prediction.

Reproduce from the repository root after installing requirements, with local clean data:
`python research/brix_phase3/paired.py --data-root /path/to/data`

The original run used trusted local decoded Parquet caches because PyArrow was unavailable in the execution environment; native PyArrow reproduction remains to be verified. The optional cache must not be obtained from an untrusted source.

Cross-study check: D10 SNP marker names use solcap_snp_sl_* identifiers and X12 uses SL2.40 coordinate identifiers; no exact matching column names. A verified marker coordinate/reference-allele/strand mapping is needed before pooling them.
