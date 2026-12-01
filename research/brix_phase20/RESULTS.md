# Phase 20 — Measured F2 offspring and sugar haplotype analysis

Input: data/tomato/tomato_offspring_and_sugar_data.zip at blob 64cdfd73eba17171ba3541e063fb89a97f00b718. Actual CSV tables decoded directly from GitHub and analyzed with fixed kernel-ridge models. The other two larger archives could not be retrieved through the connector. No external offspring test of the earlier eight shortlisted crosses.

## Koralik × NC 2 CELBR
90 unique matched F2 IDs; 459 markers; 41,261 callable genotypes, 49 missing (AA 9,910, AB 21,257, BB 10,094). WISE 90 Brix observations (mean 7.888, max 10.90), tunnel 89 (mean 5.117, max 6.75); matched-environment Pearson correlation .307. These aggregate genotype proportions are consistent with approximate F2 segregation but linked markers are dependent. No validation of map distances or recombination rates. Native marker map position units not assumed.

Phenotype-blind farthest-first 10 genotype clusters assigned to five balanced folds of 20,18,18,17,17 plants. Missing genotype distances contribute zero in clustering (49 missing calls total). Fold-only feature filtering (>=80% callable), mean imputation and scaling. Additive, 75% additive + 25% heterozygosity kernel, chromosome-balanced kernel, all ridge penalty 1. Selection budget ceil(20% per fold); ties fractionally weighted. Recall is relative to each held-out fold's observed top group. All models fixed; no tuning.

| Environment | Model | MAE | Mean within-fold Spearman | Top-group recall | Observed Brix gain |
|---|---|---:|---:|---:|---:|
| WISE | mean | .822 | — | .223 | 0 |
| WISE | additive | .777 | .293 | .450 | .727 |
| WISE | additive+dominance | .810 | .141 | .250 | .392 |
| WISE | chromosome balanced | .787 | .254 | .400 | .741 |
| tunnel | mean | .553 | — | .226 | 0 |
| tunnel | additive | .515 | .380 | .350 | .200 |
| tunnel | additive+dominance | .544 | .284 | .200 | .158 |
| tunnel | chromosome balanced | .521 | .361 | .300 | .173 |

Holding out the target environment AND genotype clusters: additive MAE 2.774 WISE, 2.751 tunnel, vs means 2.771 and 2.772; recall .20 in each. Rankings can retain weak signal, but numerical environment transfer fails without environmental covariates. Random plant fivefold sensitivity: additive MAE .774 WISE and .487 tunnel. One family only, not unseen-cross prediction or direct F2 simulation calibration.

## Xu (2026) six-haplotype panel
Source: https://doi.org/10.3390/horticulturae12030267. All 234 accessions have SSC, glucose and fructose; 193 complete six-haplotype profiles, including 191 cultivated. Restrict to cultivated for model comparisons; residual ancestry, linkage and environment remain uncontrolled. The candidate genes were originally discovered in the same dataset, so these retrospective splits do not account for GWAS feature-selection bias. Six candidate genes do not establish transport activity or causal mechanism.

15 complete profiles in cultivated subset, largest 108, next 38. Five group folds (108,38,15,15,15) hold exact haplotype profiles out together; random accession fivefold sensitivity. Categorical match kernel across genes, fixed ridge penalty 1; interaction kernel 0.5 K + 0.5 K^2. No model tuning. Selection budget ceil(20% per fold), fractional ties. Rank metric mean within-fold Spearman on nonconstant predictions. Fold sizes highly imbalanced; no inferential intervals. No exact profile held out in random-accession protocol necessarily.

| Model | Held-profile Brix MAE | Held-profile hexose MAE (mg/g) | Held-profile hexose recall |
|---|---:|---:|---:|
| mean | .822 | 7.197 | .204 |
| two ERD6-like genes | .669 | 7.109 | .213 |
| four other genes | .672 | 6.769 | .213 |
| all six | .655 | 6.759 | .213 |
| all six interaction | .687 | 6.680 | .213 |

Random accession split all-six: Brix MAE .595 vs .710 mean, recall .498 vs .209; hexose MAE 6.500 vs 6.703 mean, recall .290 vs .209. Withheld exact profile: all-six Brix recall .239, hexose recall .213 (near random .204). Small apparent MAE gains do not imply meaningful extreme-sugar selection in novel combinations.

### Genetic block and candidate complementarity
Solyc01G003192 Hap001 n156, SSC 4.865, glucose+fructose 21.778 mg/g; Hap002 n21, 5.145, 22.872; Hap003 n14, 6.816, 26.916. The same 14 carriers are Hap003 at Solyc01G003198 and Hap002 at both Solyc01G003200 and Solyc01G003201. Those four loci are inseparable in these observations. Hap002 at chr9 Solyc09G000424 n44, hexose 24.762 vs Hap001 n141, 21.639. The largest six-locus profile (all Hap001, n108) averages 20.752 mg/g and 4.782 SSC. Four chr1-block carriers with remaining two Hap001 average 30.585 mg/g, 6.167 SSC. Four carriers of alternate transporter block Hap002/Hap002/Hap001/Hap001 + chr9 Hap002/Hap001 average 30.395 mg/g, 5.410 SSC. These are small, selected observational groups. One carrier of chr1 Hap003/Hap003/Hap002/Hap002 + chr9 Hap002/Hap001 measured 16.63 mg/g despite SSC 7.10. Thus don't assume favorable effects stack. The transporter/mutase block can be treated as a candidate linked segment, not four additive independent causal variants. Parent identities/seed availability and exact genotype calls for previously shortlisted parents remain unresolved.

## Next gate
Need actual segregation and measured sugars from multiple parental families or targeted recombinants breaking the chr1 block; independent whole-genome markers for ancestry control; candidate seed identity; physiological flux measurements. Yamamoto only 30 of 90 offspring with markers, and overlap with earlier D09. The two larger archives are not yet inspected. No claim of 20 Brix or validation of simulated D03 crosses.

Reproduction: run python research/brix_phase20/reproduce.py from repository root. This is an equivalent Python implementation of the fixed analysis executed in JavaScript; the Python port has not been run against the actual archive in this environment.
