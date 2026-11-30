# Phase 6 — Stable sweetness, environment transfer and fruit mass

## Source reconciliation
Re-read archived source-derived D06 SSC sheet, genotype ID crosswalk and SNP table, and normalized phenotype Parquet using a restricted flat-Parquet decoder (Snappy, Thrift CompactProtocol, dictionary/plain DataPageV1). Cell presence and numeric agreement (numpy allclose) for all 2,133 SSC observations across 274 rows. 273 unique matched lines, 2,124 observations, nine environments; one unmatched line (nine observations) excluded. 8.685% missing SNP calls. D03 prior export reconciles with normalized source on 2,285 common IDs to within 0.000334 Brix (rounding). Not independent verification against original publisher files; no new independent panel acquired.

## Environment effects
For 121 complete-case lines across nine environments, descriptive two-way sum-of-squares fractions: 50.328% environment, 16.039% line, 33.633% residual including G×E. Not heritability; no within-cell plant replicates and complete-case selection may bias the result. Median pairwise Spearman between environments 0.227. Of 153 observations ≥10°, 147 were in two salinity environments; these are repeated observations, not independent genotypes.

Source: Diouf et al. 2020, https://doi.org/10.1093/jxb/eraa265; data https://doi.org/10.15454/UVZTAV. SSC is available in nine of the study's twelve environments.

## Held-out experiments
Five genotype-similarity grouped folds (16 phenotype-blind clusters) crossed with nine environment holdouts (45 test cells). Training-only scaling and additive environment effects; fixed ridge penalties. Known environment permits training labels in that environment; unseen environment excludes all its labels. Treatment is assumed known; treatment means learned from training environments with pooled fallback for unique treatment. Founder features: fixed 5 Mb bins, 149 positions and 1,192 founder probabilities. Comparisons are exploratory; same lines recur across environments so test cells are dependent. No formal uncertainty intervals. Top selection budget ceil(10% per cell); arbitrary tie breaking, expected random baseline per cell.

| Model | Unseen genotype + environment MAE |
|---|---:|
| Pooled training mean | 1.5024 |
| Stable SNP | 1.4655 |
| Treatment mean | 1.3473 |
| Treatment-aware SNP | 1.3171 |

SNP selection differential +0.6476°, recall 26.41% versus random expectation 10.90%, mean rank correlation 0.252. Treatment-aware SNP has the same ranking as stable SNP; the absolute-error gain comes from treatment baseline. Treatment reaction norms and founder features did not improve selection. Known-environment mean MAE 0.9621 versus stable SNP 0.9213.

Stable line effect target relative to training environment means: SNP MAE 0.4806°, mean within-fold rho 0.4573, top-decile recall 12/30 (40%), selected adjusted Brix differential +0.7310°. Founder-only recall 4/30; mixed 9/30. These are environment-adjusted observed line differences, not additive offspring breeding values.

## Fruit mass audit
210 paired lines with Brix and mass in both salinity environments: +1.9386° mean Brix in higher-salinity trial; fruit mass 17.595 versus 23.331 g. Median high/low mass ratio 0.7479; median Brix × fresh mass ratio 0.9441. This product is a crude proxy, not actual sugar or soluble-solids mass (juice fraction, composition and sampling differ). Spearman correlation between Brix and mass changes −0.314. Observational contrasts do not prove a causal treatment effect.

## Reproduction
Original clean archives required. Dependencies: Python, numpy, pandas, scipy, scikit-learn, thrift, system libsnappy.so.1. Set TOMATO_ARCHIVE_03 and TOMATO_ARCHIVE_04 to the archive paths, optionally TOMATO_SEED_SCREEN to the prior export. Local pipeline: load.py, founder.py (executes run.py), weight.py. Decoded accession-level TSVs remain local. This public report summarizes the local Phase 6 package. Independent validation and additional data acquisition remain outstanding.
