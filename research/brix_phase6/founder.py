import os
"""Founder-haplotype and treatment-aware alternatives; fixed parameters."""
from run import *
from parq import read,meta
import zipfile,re
from scipy.linalg import solve
z=zipfile.ZipFile(os.environ.get('TOMATO_ARCHIVE_03','/mnt/data/tomato-clean-03-of-04.zip')); raw=z.read('clean/genotypes/D06_founder_probabilities.parquet'); cols=[a[4].decode() for a in meta(raw)[2][1:]]
positions={}
for col in cols:
 mo=re.fullmatch(r'X(\d+)_([0-9]+), Founder ([1-8])',col)
 if mo:
  c,p,f=map(int,mo.groups());positions.setdefault((c,p),[]).append(col)
bins={}
for (c,p),cl in positions.items():
 assert len(cl)==8
 k=(c,p//5_000_000);err=abs(p-(k[1]+.5)*5_000_000)
 if k not in bins or err<bins[k][0]:bins[k]=(err,cl)
keep=[a for _,cl in bins.values() for a in cl];f=read(raw,keep+['native_magic_id']);f.native_magic_id=f.native_magic_id.astype(str);f=f.set_index('native_magic_id');assert f.index.is_unique
F=f.loc[m.loc[ids],keep].to_numpy(float);assert np.isfinite(F).all() and F.min()>=-1e-7 and F.max()<=1+1e-7;assert np.allclose(F.reshape(N,-1,8).sum(2),1,atol=1e-5);print('founder bins',len(bins),'features',F.shape[1])
categories=np.array(['salt' if x in ['HSMor16','LSMor16'] else 'water deficit' if x.startswith('WD') else 'heat' if x.startswith('HAv') else 'control' for x in env]);
def kernels(A,tr,te):
 a,b=std(A[tr],A[te]);return (a@a.T/a.shape[1],b@a.T/a.shape[1])
def fit(K,H,y,pen):return H@solve(K+pen*np.eye(len(K)),y-y.mean(),assume_a='pos')+y.mean()
rr=[];ss=[]
for fold,(tr,te) in enumerate(GroupKFold(5).split(X,groups=groups)):
 for j in range(E):
  t=te[np.isfinite(Y[te,j])];actual=Y[t,j];k=int(np.ceil(.1*len(t)))
  for mode in ['known','unseen']:
   es=np.arange(E) if mode=='known' else np.delete(np.arange(E),j)
   yy=Y[np.ix_(tr,es)];keep=np.isfinite(yy).any(1);tt=tr[keep];yy=yy[keep];mu,a,e=effects(yy)
   ks,hs=kernels(X,tt,t);kf,hf=kernels(F,tt,t);km,hm=(ks+kf)/2,(hs+hf)/2
   base=np.nanmean(Y[tt,j]) if mode=='known' else mu
   related=np.where(categories[es]==categories[j])[0];tbase=base if mode=='known' else (mu+e[related].mean() if len(related) else mu)
   models={'stable_snp':base+fit(ks,hs,a,1),'stable_founder':base+fit(kf,hf,a,1),'stable_mixed':base+fit(km,hm,a,1),'treatment_mean':np.full(len(t),tbase),'treatment_mixed':tbase+fit(km,hm,a,1),'treatment_snp':tbase+fit(ks,hs,a,1)}
   if len(related):
    residual=yy[:,related]-mu-a[:,None]-e[related];valid=np.isfinite(residual).any(1);v=tt[valid];response=np.nanmean(residual[valid],1)
    k1,h1=kernels(X,v,t);k2,h2=kernels(F,v,t);dev=fit((k1+k2)/2,(h1+h2)/2,response,2)
   else:dev=np.zeros(len(t))
   models['treatment_reaction_norm']=models['treatment_mixed']+dev
   for name,p in models.items():
    top=np.argsort(p)[-k:];truth=np.argsort(actual)[-k:];constant=np.ptp(p)<1e-10;diff=0 if constant else actual[top].mean()-actual.mean();rec=k/len(t) if constant else len(set(top)&set(truth))/k;rho=np.nan if constant else spearmanr(actual,p).statistic
    rr.append([fold,env[j],mode,name,len(t),k,np.mean(abs(p-actual)),rho,diff,rec])
 mu,a,e=effects(Y[tr]);actual=np.nanmean(Y[te]-mu-e,1);k=int(np.ceil(.1*len(te)));ks,hs=kernels(X,tr,te);kf,hf=kernels(F,tr,te)
 for name,K,H in [('SNP',ks,hs),('founder',kf,hf),('mixed',(ks+kf)/2,(hs+hf)/2)]:
  p=fit(K,H,a,1);top=np.argsort(p)[-k:];ss.append([fold,name,len(te),k,np.mean(abs(p-actual)),spearmanr(p,actual).statistic,actual[top].mean()-actual.mean(),len(set(top)&set(np.argsort(actual)[-k:]))])
rr=pd.DataFrame(rr,columns=['fold','environment','mode','model','n','k','mae','rho','selection_gain','recall']);rr.to_csv(P/'founder_folds.tsv',sep='\t',index=False)
summary=[]
for keys,g in rr.groupby(['mode','model']): summary.append([*keys,np.average(g.mae,weights=g.n),g.rho.mean(),np.average(g.selection_gain,weights=g.k),np.average(g.recall,weights=g.k)])
su=pd.DataFrame(summary,columns=['mode','model','mae','mean_rho','selection_gain','recall']);su.to_csv(P/'founder_summary.tsv',sep='\t',index=False);print(su.to_string(index=False))
s=pd.DataFrame(ss,columns=['fold','model','n','k','mae','rho','selection_gain','hits']);s.to_csv(P/'founder_stable.tsv',sep='\t',index=False)
for name,g in s.groupby('model'):print('stable',name,np.average(g.mae,weights=g.n),g.rho.mean(),np.average(g.selection_gain,weights=g.k),g.hits.sum()/g.k.sum())
