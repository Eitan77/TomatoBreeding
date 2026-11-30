# Phases 15–18: functional allele verification and physiological scenarios

## Evidence audit
- LA1924: SlSPS1 high-SSC AG promoter variant at −2355 validated in the 2026 study (https://doi.org/10.1111/pbi.70751). STP1 and LIN5 regions colocalize with known functional variants; exact allele sequences still need confirmation from supplementary alignments. CDPK27/26 remain unresolved.
- LA1924 specific variant file listed at https://solgenomics.net/ftp/genomes/tomato100/March_02_2020_sv_landscape/variants/ (LA1924.ont.v1.0.s.vcf.gz). Download failed DNS. Archived D68 joint file is structural variants only; D69 VCF has no individual samples.
- Independent TS-79–LA1924 mappings in CN106929586A and Ruiling Li thesis accession table (https://iris.unito.it/retrieve/e36e0e1a-f9e1-4c33-8e6b-b0cb29e6b7ed/PhD_Thesis_Ruiling_LI_UNITO_print_format.pdf). Archived D64 TS-79 is PIM, STP1 insertion-positive, SSC 3.6667. Provisional only: external IDs absent in D64 and code reuse is documented. Not a confirmed cross-study phenotype join. Thesis parsed text inspected; page screenshot returned 403.
- D72/D65 strict external-ID matches: LA2093 LIN5 G, CDPK27 one insertion copy; LA0480, LA1242, LA2184 LIN5 G and two insertion copies. LA1245 LIN5 G, provisional STP1 insertion, no strict CDPK27 call. No candidate's SlSPS1 call confirmed except LA1924. No confirmed complementary two-parent stack yet.
- USDA LA1924 record says unavailable (https://npgsweb.ars-grin.gov/gringlobal/accessiondetail?id=1129145); TGRC/author availability not confirmed.
- New BSA sequence accession PRJNA1461373; no new sequence matrix downloaded.

## Physiological scenario calculation
Published model (https://doi.org/10.1093/jxb/erag331) reports +7% hexose concentration and fresh weight from doubling vacuolar sucrose carrier capacity, and sensitivity to vacuolar pH difference spanning −44% to +31% hexose concentration and −10% to +17% fresh weight. These are parameter perturbations, not natural allele effects. They cannot be assumed independent or transferable to LA1924.

The accounting model B1=B0*((1−f)+f*g)/m assumes fixed non-sugar soluble mass and equivalent juice fraction. f is initial sugar share, g sugar mass multiplier, m final/initial fresh mass ratio. Tested 60 target scenarios and 64 illustrative sensitivity cases. At f=0.75 and m=1, baseline 12° requires +88.9% sugar mass to reach 20°; 14.2° requires +54.5%. Multiplying the two favorable published sensitivity responses as a deliberately hypothetical independent scenario yields 15.01° starting at 12°, or 17.76° starting at 14.2°. Neither is a forecast, biological bound, nor an attainable allele stack. Complete overlap gives 14.35° and 16.99°, respectively. Code verifies the target algebra.

## Decision
Do not promote a specific LA1924 donor as optimal until its CDPK27 and other alleles are called. Verify the D03 p-460-1 × p-850-1 experimental route in parallel. Prioritize naturally varying tonoplast transport/pH regulation, with direct sugar and dry-mass measurements. No calibrated physiological model or independent validation acquired in this phase.
