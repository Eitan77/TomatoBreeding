"""Phase 6: original MAGIC environment-table reconciliation and held-out genotype/environment prediction. Input TSVs from load.py; do not publish accession-level inputs."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='2'
from pathlib import Path
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error
P=Path(__file__).parent
s=pd.read_csv(P/'Phenotype_per_Environment.xlsx__SSC.tsv',sep='\t',dtype=str);s=s.drop(columns='source_row');s.columns=s.iloc[0];s=s.iloc[1:].set_index('Genotype').apply(pd.to_numeric,errors='coerce');assert s.index.is_unique
m=pd.read_csv(P/'Geno_ID.csv.tsv',sep='\t',dtype=str).iloc[1:].set_index('column_1').column_2;assert m.index.is_unique and m.is_unique
x=pd.read_csv(P/'D06_MAGIC_RILs_Genotypes.tsv',sep='\t',dtype=str).set_index('Magic_ID');assert x.index.is_unique
b=pd.read_csv(P/'brix.tsv',sep='\t');q=b[b.source_id.eq('D06')].assign(id=lambda d:d.accession_id.str.split(':',n=1).str[-1]);assert not q.duplicated(['id','environment']).any();v=q.pivot(index='id',columns='environment',values='value_numeric').reindex(index=s.index,columns=s.columns)
assert np.array_equal(s.notna(),v.notna());assert np.allclose(s,v,equal_nan=True)
ids=s.index.intersection(m.index[m.isin(x.index)]);Y=s.loc[ids].to_numpy();X=x.loc[m.loc[ids]].replace({'A':0,'B':2,'H':1}).apply(pd.to_numeric,errors='coerce').to_numpy(float);env=s.columns.to_numpy();assert len(ids)==len(set(ids));N,E=Y.shape
print('matched',N,'observations',np.isfinite(Y).sum(),'unmatched',len(s)-N,'source exact match',np.isfinite(s).sum().sum());print('missing markers',np.isnan(X).mean())
# Covariate-only groups; not pedigree.
def std(a,b):
 mu=np.nanmean(a,axis=0);sd=np.nanstd(a,axis=0);k=np.isfinite(mu)&(sd>.08)&(np.isfinite(a).mean(0)>=.7)
 return np.nan_to_num((a[:,k]-mu[k])/sd[k]),np.nan_to_num((b[:,k]-mu[k])/sd[k])
z,_=std(X,X);groups=fcluster(linkage(z[:,::max(1,z.shape[1]//384)],method='ward'),16,criterion='maxclust')
# Environment means, paired contrasts, repeated measurements; complete-case descriptive variance partition.
r=[]
for j in range(E):
 a=Y[:,j];r.append([env[j],np.isfinite(a).sum(),np.nanmean(a),np.nanstd(a,ddof=1),np.nanmax(a),np.sum(a>=10)])
pd.DataFrame(r,columns=['environment','n','mean','sd','max','n_ge10']).to_csv(P/'environment_summary.tsv',sep='\t',index=False)
cor=pd.DataFrame(Y,columns=env).corr(method='spearman');cor.to_csv(P/'environment_rank_correlation.tsv',sep='\t')
cc=Y[np.isfinite(Y).all(1)]; grand=cc.mean();a=cc.mean(1)-grand;e=cc.mean(0)-grand;res=cc-grand-a[:,None]-e[None,:];ss=[E*np.sum(a*a),len(cc)*np.sum(e*e),np.sum(res*res)];print('complete',len(cc),'ss fraction line,env,residual',np.array(ss)/sum(ss));print('median pair correlation',np.nanmedian(cor.to_numpy()[np.triu_indices(E,1)]))
# Measure observed matched site contrasts; not causal treatment effect due design and missingness.
for a,b in [('HAvi17','Avi17'),('WDIs15','Is15'),('WDMor15','Mor15'),('HSMor16','LSMor16')]:
 d=Y[:,list(env).index(a)]-Y[:,list(env).index(b)];print(a,b,'paired n',np.isfinite(d).sum(),'mean difference',np.nanmean(d))
# Train-only two-way additive phenotype target, estimated with alternating least squares.
def effects(Y):
 mu=np.nanmean(Y); a=np.zeros(Y.shape[0]);e=np.zeros(Y.shape[1]);
 for _ in range(30):
  a=np.nanmean(Y-mu-e,1);a=np.nan_to_num(a);e=np.nanmean(Y-mu-a[:,None],0);e=np.nan_to_num(e);e-=e.mean();
 return mu,a,e
# Ridge predicts stable line effects; fixed penalties, tune only by inner group CV on observed training environments.
def ridge(tr,te,target,pen):
 a,b=std(X[tr],X[te]); model=Ridge(alpha=pen*a.shape[1],solver='lsqr',tol=1e-7);model.fit(a,target);return model.predict(b)
def getscore(tr,te,es,pen):
 yy=Y[np.ix_(tr,es)];keep=np.isfinite(yy).any(1);tr=tr[keep];yy=yy[keep];mu,a,e=effects(yy);return ridge(tr,te,a,pen),mu,e
# For known environment, compare numeric prediction against train-only environmental mean. Unknown environment: rank within environment, and absolute prediction using pooled train mean.
rows=[]; predrows=[]
for fold,(tr,te) in enumerate(GroupKFold(5).split(X,groups=groups)):
 for j in range(E):
  t=te[np.isfinite(Y[te,j])];actual=Y[t,j];
  if not len(t):continue
  for mode in ['known','unseen']:
   es=np.arange(E) if mode=='known' else np.delete(np.arange(E),j)
   scores,mu,e=getscore(tr,t,es,1.)
   base=np.nanmean(Y[tr,j]) if mode=='known' else mu
   pred=base+scores
   # comparator: per-marker ancestry burden (not biologically calibrated), and single-environment ridge for known environments
   methods={'mean':np.full(len(t),base),'stable_ridge':pred}
   if mode=='known':
    tt=tr[np.isfinite(Y[tr,j])];methods['single_environment_ridge']=ridge(tt,t,Y[tt,j],1.)
   for name,p in methods.items():
    k=max(1,int(np.ceil(.1*len(t))));sel=np.argsort(p)[-k:]; best=np.argsort(actual)[-k:];mean=np.mean(actual); expected=k/len(t)
    diff=0 if name=='mean' else actual[sel].mean()-mean;rec=expected if name=='mean' else len(set(sel)&set(best))/k
    rho=np.nan if name=='mean' or len(t)<3 else spearmanr(actual,p).statistic
    rows.append([fold,env[j],mode,name,len(t),k,mean_absolute_error(actual,p),rho,diff,rec])
    for ii,a,pp in zip(t,actual,p):predrows.append([fold,env[j],mode,name,ii,a,pp])
r=pd.DataFrame(rows,columns=['fold','environment','mode','model','n','k','mae','rho','selection_gain','recall']);r.to_csv(P/'fold_results.tsv',sep='\t',index=False)
for keys,g in r.groupby(['mode','model']):print(keys,'MAE',np.average(g.mae,weights=g.n),'mean rho',g.rho.mean(),'selection gain',np.average(g.selection_gain,weights=g.k),'recall',np.average(g.recall,weights=g.k))
# Stable genetic value: estimate held-out line effects relative to the training environment means, no use of test line in the model.
a=[]
for fold,(tr,te) in enumerate(GroupKFold(5).split(X,groups=groups)):
 mu,aa,ee=effects(Y[tr]);score=ridge(tr,te,aa,1.);target=np.nanmean(Y[te]-mu-ee,1);k=int(np.ceil(.1*len(te)));top=np.argsort(score)[-k:];a.append([fold,len(te),k,np.mean(abs(score-target)),spearmanr(score,target).statistic,target[top].mean()-target.mean(),len(set(top)&set(np.argsort(target)[-k:]))])
a=pd.DataFrame(a,columns=['fold','n','k','mae','rho','selection_gain','hits']);a.to_csv(P/'stable_line_results.tsv',sep='\t',index=False);print('stable',a.to_string(index=False),'weighted gain',np.average(a.selection_gain,weights=a.k),'recall',a.hits.sum()/a.k.sum())
# D03 original normalized phenotype vs prior exported seed screen exact key and values
seed=Path(os.environ.get('TOMATO_SEED_SCREEN','/mnt/data/tomato_seed_access/all_research_material_seed_screen.csv'))
if seed.exists():
 old=pd.read_csv(seed);old=old[old.study.eq('D03') & old.Brix_mean.notna()];b=pd.read_csv(P/'brix.tsv',sep='\t');q=b[b.source_id.eq('D03')].groupby('accession_id').value_numeric.mean();d=old.assign(original=old.study_material_id.map(q)).dropna(subset=['original']);print('D03 export comparison',len(d),'max abs diff',np.max(abs(d.original-d.Brix_mean)))
