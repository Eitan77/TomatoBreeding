# Phases 8–13: virtual breeding and physiological complementarity

Exploratory D03 results; no validated offspring Brix forecasts or new independent genotype–phenotype panel.

- 1,127 lines, 255 genetic-map bins, 634,501 pairs, 308,844 with >=98% joint bin coverage. Ridge grouped validation MAE 1.025–1.061, top-decile recall 43.0–45.6%. Eight pairs × 16,384 simulated F2 genotypes.
- Haldane linkage model uses parental bin ancestry fractions. Missing bins mean-imputed. Dominance, epistasis, environment, fertility and segregation distortion omitted. Full-fit selection is exploratory.
- Four parental-cluster-exclusion sensitivity models (1, 5, 10 cM and chromosome-balanced 5 cM). Median analytical upper-tail scores among shortlisted pairs: p-460-1 × p-850-1 11.40; p-1108-1 × p-1433-1 11.18; p-850-1 × p-906-2 11.08; p-1258-1 × p-460-1 11.02; p-192-1 × p-796-1 10.87; p-1596-1 × p-460-1 8.70. Full-marker sensitivity timed out. No confidence interval or independent offspring test.
- Strict LIN5/CDPK27 audit: 71 matched accessions, 30 conflicting code joins excluded. Held-taxon MAE mean 1.445, LIN5 1.222, CDPK27 1.447, additive 1.219, interaction 1.267. LA2184, LA0480, LA1242 carry favorable LIN5 and two CDPK27 insertion copies, but dosage superiority is unproven. STP1 identities unresolved.
- Sequential independent-locus optimizer: 48 plants across three selfing generations gives modeled fixation probability 98.94% for four desired loci, 94.42% for five, 83.35% for six. Conditional on viable initially heterozygous F1, unlinked loci, perfect genotyping and no losses. Monte Carlo checks 20,000 replicates.
- Multi-trait analysis: 65,536 additional genotype draws. Brix/log mass/log solids proxy grouped MAE 1.027/0.430/0.425. For p-460-1 × p-850-1, selecting top 10% on sweetness alone gives modeled mean score 11.14, median mass 10.58 g, median proxy 1.245; joint objective gives 10.99, 12.00 g, 1.382. Proxy is not direct sugar mass.
- Seed availability unverified for specific D03 parents. TGRC LOST subset workbook could not be retrieved. No calibrated physiological forecasting model yet.

See stack_design.py for the executable Mendelian budget optimizer. The virtual-cross analysis scripts and aggregate tables are in the separately delivered research package.
