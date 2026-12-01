# Phase 21 — Maximize sweetness jointly with growing conditions

Objective: maximum fresh ripe-fruit Brix and sugar concentration; no commercial size or yield constraint. Preserve edibility and reproductive viability; exclude postharvest dehydration.

## Albert D36 paired drought data
https://doi.org/10.1093/jxb/erw411 — archived native Supplementary Tables S1/S2. 139 complete pairs. Control/stress Brix 6.619/7.456 (+12.64%); glucose+fructose fresh-mass concentration 4.320/5.008 (+15.93%); fruit mass −18.96%; dry matter concentration +11.37%. Dry-mass hexose index +2.59%, uncertain. Fruit sugar mass proxy −2.02%, uncertain. 119/139 Brix gains, 106/139 hexose gains, 67/139 gains in Brix and both fresh/dry hexose. Top 21 control accessions (ties) averaged −.051 Brix change; 9 improved Brix, 6 improved both Brix and hexose. Baseline-response Spearman −.526 is susceptible to regression to the mean.

New seed leads: Mex-115 (T102979) 11.10 control /10.97 drought, 2.36 g control, 7.713/8.126 fresh-mass hexose source units. Mex-113 11.37/9.67; Mex-116 11.20/9.90; Mex-114 9.57/10.30; Mex-86 8.87/10.00. MALAGA source; current seed availability unverified.

139 matches, 6098 unique marker positions after excluding duplicate S11_50814744 columns, 98.586% callable. Dosage per source minor allele. Five held genetic-cluster folds, fold-only scaling/imputation, fixed ridge alpha=marker count. Top ~15% selected per fold.

| Trait | Mean MAE | Genomic MAE | Mean within-fold Spearman | Selection gain | Recall |
|---|---:|---:|---:|---:|---:|
| Control Brix | .979 | .814 | .342 | .446 | .280 |
| Drought Brix | .815 | .704 | .372 | .714 | .440 |
| Max observed Brix | .868 | .723 | .432 | .767 | .440 |
| Brix response | .672 | .719 | -.097 | -.013 | .160 |
| Stress hexose | .735 | .664 | .276 | .417 | .360 |
| Hexose response | .876 | .892 | .144 | .013 | .240 |

SLC-only 109 lines: max Brix MAE .760 vs .951 mean, selection gain .421, recall .389. Response model still worse than mean. Max is best of two observed conditions, not forecast of new environment.

## MAGIC D06 salinity
https://pmc.ncbi.nlm.nih.gov/articles/PMC7501811/ — 214 genotyped paired lines, ordinary mean 5.913, low salinity 7.806, high 9.721. High wins 178/214, retrospective oracle improves .142 over always high. Max 13.0 H10_236 under low salinity; 10.0 high. Held-group selection under high salinity: random 9.726, ordinary-environment genomic model 9.781, high-environment model 10.135. Genomic adaptive policies select high for every line, no improvement. Response mean fold Spearman .050. No independent family or untested environment validation. Ordinary environments differ in year and site.

## Mechanisms
ERDL6-mediated glucose efflux can stimulate TST import through SnRK2.3/AREB1 feedback (https://doi.org/10.1038/s41477-023-01443-8). SlTST3a disruption increases abundance of efficient SlTST1 (https://pmc.ncbi.nlm.nih.gov/articles/PMC12143150/); no confirmed favorable natural variant. S. chmielewskii LA1028 Sucr/TIV1 offers a separate sucrose-storage mechanism, but introgressed sucr alone did not consistently increase SSC (https://pubmed.ncbi.nlm.nih.gov/24169782/). Historical high-solids prebreds LA1500–1503 and LA1563 are candidates for comparison, not confirmed sucr carriers. Current seed stock and edibility need verification.

Hydroponic timing matters: one study found 9.9 Brix whole-duration salinity versus 6.2 control and 9.1 late treatment (https://www.jstage.jst.go.jp/article/jjshs/75/5/75_5_392/_article). Do not transfer these gains to elite lines. Factorial trials with independent reservoirs, clonal or replicated plants, EC, fruit load, and direct sugar assays are the next gate. No universal growth recipe or validated 20 Brix path.

The executed Python scripts, aggregate fold tables and detailed results are in the separately delivered Phase 21 archive. No new external dataset was downloaded.