# Project 20 — Phase 25 research thesis
Objective: reproducible fresh ripe cherry tomato at 20 Brix, working 10–30 g mean fruit weight, matched well-watered conditions, high measured sugar rather than water concentration. Yield is secondary; fertility and edibility retained. Aspirational, not achieved.

## New size-constrained screen
D03 archive 04 native tables, 1,122 matched lines, 628,881 parental pairs, 307,305 >=98% joint bin coverage. 255 map bins; 152 shortlisted families x 4,096 simulated genotypes = 622,592 draws (common random origins); Haldane linkage, bin ancestry approximation, missing bins mean-imputed. Three fixed ridge penalties. Five held genetic-group folds: Brix MAE 1.105–1.128, log fruit mass MAE .477–.520; size precision .555–.561. Among 555 measured 10–30g lines, 18 >=10 Brix, max 13.1.

Median conditional modeled F2 p99 score across penalties and modeled cherry-size fraction:
- p-1077-1 × p-906-2: 11.632, .915
- p-850-1 × p-906-2: 11.629, .908
- p-1156-1 × p-192-1: 11.569, .991
- p-192-1 × p-850-1: 11.558, .851
- p-460-1 × p-850-1: 11.316, .940

Full-fit, post-selected scores, not calibrated offspring Brix forecasts; max conditional p99 12.448 across specifications. No independent offspring validation or confirmed access to specific D03 seeds. Cannot infer biological ceiling from shrinkage models.

## New allele audit
Original D72/D65/D64 tables, external ID or cultivar-name concordance plus taxon and code, no conflicting external IDs; STP1 code/taxon-only links provisional. Within cherry-type SLC, LIN5 n94 +1.148 Brix (row bootstrap 95% .605–1.654), log-mass adjusted +.852 (.379–1.342). STP1 n104 +.697 (.102–1.342), no mass data. Three-locus complete provisional n41, log-mass adjusted LIN5 +.623 (-.363,1.585), CDPK27 per copy +.063 (-.286,.404), STP1 -.207 (-.997,.635). No causal or independent effect estimates; linkage, population structure, ascertainment and mass adjustment confound. Brown Berry and Lemon Drop retain provisional opposite LIN5/STP1 calls and shared homozygous CDPK27 insertion; actual seed-lot genotyping required. Their cross tests complementarity, not a 20 Brix forecast.

## Thesis
Select highest reproducible normal-sized retail parent (Sweet Aperitif a lead, 13.5 catalog rating not validated mean; compare Honeydrop and Sun Gold F1). Sequence actual seed lots and introduce only missing verified favorable variants. Prioritize functional natural SlSPS1, LIN5 and STP1, then test distinct early-starch AGPL1 and vacuolar transport/storage pathways. Do not double count distinct LIN5 alleles or natural CDPK27 variant vs knockout. SlAKR9 is a secondary chr9 hypothesis with size/linkage concerns. TST3a, SWEET7a/14, SWEET16 and ALS1 results demonstrate physiological leverage, but accessible natural alleles not established. Fgr and SlINVINH3 shift sugar composition and are not proven Brix gains.

Approximate fixed-mass sugar balance: 13.5 Brix requires +64.2% sugar mass at assumed 75% initial sugar fraction and unchanged nonsugar solids; three independent equal gains ~18% each. Not a forecast or evidence that these effects stack.

## Next experiment
Common-garden 6–10 plants/cultivar, randomized blocks, multiple fruits/trusses, Brix/weight/direct sugars/dry matter, plant experimental unit. Genotype several plants/lot. Elite × verified missing-allele donor directly if possible. Brown Berry × Lemon Drop parallel factorial donor cross if genotypes confirmed; 96–192 F2 for multiple independent homozygous classes, not merely one target genotype (47 plants give ~95% probability of at least one double homozygote under ideal two-unlinked-locus assumptions). Replicate independent F3 families with parents. Backcross/select toward elite, add validated starch/storage mechanisms one at a time. Require repeated >=20 mean Brix at cherry size, measured sugars and viable seeds before declaring success.

Sources: https://doi.org/10.1111/pbi.70751 ; https://doi.org/10.1111/pbi.14471 ; https://doi.org/10.1093/hr/uhad009 ; https://doi.org/10.1038/s41586-024-08186-2 ; https://pubmed.ncbi.nlm.nih.gov/16770584/ ; https://doi.org/10.3390/horticulturae12030267 ; https://pubmed.ncbi.nlm.nih.gov/40055896/ ; https://doi.org/10.1111/tpj.16310 ; https://doi.org/10.3389/fpls.2026.1927332 ; https://doi.org/10.1002/moda.70040

No new complete genomic datasets downloaded; no validated 20 Brix path, exact retail genomes or proof of joint effects. Full thesis, executed scripts and aggregate tables delivered separately in Project 20 research archive.