"""Descriptive Brix/fruit-mass associations and within-line salinity contrasts; no direct sugar mass measurement."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
P=Path(__file__).parent

def table(path):
 s=pd.read_csv(path,sep='\t',dtype=str).drop(columns='source_row');s.columns=s.iloc[0];return s.iloc[1:].set_index('Genotype').apply(pd.to_numeric,errors='coerce')
s=table(P/'Phenotype_per_Environment.xlsx__SSC.tsv'); w=table(P/'fruit_weight.tsv');m=pd.read_csv(P/'Geno_ID.csv.tsv',sep='\t',dtype=str).iloc[1:].set_index('column_1').column_2;x=pd.read_csv(P/'D06_MAGIC_RILs_Genotypes.tsv',sep='\t',dtype=str).set_index('Magic_ID');ids=s.index.intersection(m.index[m.isin(x.index)]);s=s.loc[ids];w=w.reindex(index=ids,columns=s.columns)
r=[]
for e in s:
 a=pd.concat([s[e],w[e]],axis=1).dropna();a.columns=['brix','g'];r.append([e,len(a),a.brix.mean(),a.g.mean(),spearmanr(a.brix,a.g).statistic,a.loc[a.brix>=10,'g'].median(),a.loc[a.brix<10,'g'].median()])
pd.DataFrame(r,columns=['environment','paired_n','mean_brix','mean_fruit_mass_g','spearman_brix_mass','median_mass_ge10','median_mass_lt10']).to_csv(P/'fruit_mass_summary.tsv',sep='\t',index=False)
print(pd.read_csv(P/'fruit_mass_summary.tsv',sep='\t').to_string(index=False))
a=pd.concat([s.HSMor16,s.LSMor16,w.HSMor16,w.LSMor16],axis=1).dropna();a.columns=['brix_high','brix_low','mass_high','mass_low'];print('salt paired',len(a),'brix mean difference',np.mean(a.brix_high-a.brix_low),'mass mean high/low',a.mass_high.mean(),a.mass_low.mean(),'median mass ratio',np.median(a.mass_high/a.mass_low),'median soluble-solids proxy ratio',np.median(a.brix_high*a.mass_high/(a.brix_low*a.mass_low)))
print('high salt fruit mass and brix paired changes correlation',spearmanr(a.brix_high-a.brix_low,a.mass_high-a.mass_low).statistic)
