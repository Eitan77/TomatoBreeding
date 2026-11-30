"""Paired line/testcross genomic prediction; exploratory grouped validation."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='2'
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.linalg import solve
from sklearn.model_selection import GroupKFold

def load(root,cache):
    def read(name):
        return pd.read_pickle(cache/f'{name}.pkl') if cache else pd.read_parquet(root/'clean'/f'{name}.parquet')
    g=root/'clean/genotypes'; d=pd.read_csv(g/'D03_introgression_calls.tsv.gz',sep='\t',index_col=0)
    d=d.loc[~d.index.duplicated(keep=False)]; m=pd.read_csv(g/'D03_markers.tsv',sep='\t')
    assert np.array_equal(d.columns.astype(str),m.marker.astype(str))
    ph=read('phenotypes'); ph=ph[ph.source_id.eq('D03') & ph.trait.eq('soluble solids Brix') & ph.unit.eq('°Brix') & ph.value_numeric.notna()]
    r=pd.read_csv(root/'clean/genotype_samples.tsv',sep='\t',dtype=str)
    good=set(r.loc[r.source_id.eq('D03') & ~r.match_evidence.str.startswith(('Repeated','Native genotype ID only'),na=True),'accession_id'])
    c=read('crosses'); c=c[c.source_id.eq('D03')].drop_duplicates('offspring_id',keep=False)
    line=ph[ph.accession_id.isin(good) & ~ph.accession_id.str.endswith('|BILH')].groupby('accession_id').value_numeric.mean()
    h=ph[ph.accession_id.str.endswith('|BILH')].copy(); h['parent']=h.accession_id.map(c.set_index('offspring_id').known_parent_id)
    h=h[h.parent.eq(h.accession_id.str.removesuffix('|BILH'))]; hyb=h.groupby('parent').value_numeric.mean()
    ids=sorted(set(line.index)&set(hyb.index)&set('D03:'+d.index.astype(str)))
    x=d.loc[[i[4:] for i in ids]].replace({1:0,3:2}).to_numpy(np.float32); x[~np.isin(x,[0,2])]=np.nan
    return x,np.c_[line.loc[ids],hyb.loc[ids]],m

def standard(a,b):
    n=np.isfinite(a).sum(0); mu=np.divide(np.nansum(a,0),n,out=np.zeros(a.shape[1]),where=n>0)
    za=np.nan_to_num(a-mu); sd=np.sqrt((za**2).sum(0)/np.maximum(n,1)); keep=(n>=.7*len(a))&(sd>.08)
    return za[:,keep]/sd[keep],np.nan_to_num(b[:,keep]-mu[keep])/sd[keep],keep

def segments(x,m):
    labels=np.array([f'{c}:{int(p//5)}' for c,p in zip(m.chromosome,m.genetic_position_cM)])
    names=np.unique(labels); out=[]
    for label in names:
        a=x[:,labels==label]; n=np.isfinite(a).sum(1)
        out.append(np.divide(np.nansum(a,1),n,out=np.full(len(a),np.nan),where=n>0))
    return np.array(out).T,names

def kernel(a,b): return a@a.T/max(1,a.shape[1]),b@a.T/max(1,a.shape[1])
def fit(k,v,y,pen):
    mu=y.mean(0); return mu+v@solve(k+np.eye(len(k))*pen,y-mu,assume_a='pos')

def evaluate(x,s,y,tr,te):
    a,b,_=standard(x[tr],x[te]); q,w,keep=standard(s[tr],s[te]); k,v=kernel(a,b); ks,vs=kernel(q,w)
    pred={}; yy=(y[tr]-y[tr].mean(0))/y[tr].std(0); score=q.T@yy/len(tr)
    for pen in [.1,1.,5.]:
        pred[f'snp_{pen}']=fit(k,v,y[tr],pen); pred[f'segment_{pen}']=fit(ks,vs,y[tr],pen)
        for n in [4,12]:
            ix=np.argsort(np.max(abs(score),axis=1))[-n:]; kr,vr=kernel(q[:,ix],w[:,ix])
            pred[f'region{n}_{pen}']=fit(.75*k+.25*kr,.75*v+.25*vr,y[tr],pen)
        for shrink in [.5,1.]:
            cov=np.corrcoef(yy.T)*shrink+np.eye(2)*(1-shrink); eig,U=np.linalg.eigh(cov); z=yy@U
            zz=np.column_stack([fit(k,v,z[:,i],pen/max(eig[i],.05)) for i in range(2)])
            pred[f'paired_{shrink}_{pen}']=(zz@U.T)*y[tr].std(0)+y[tr].mean(0)
    pred['mean']=np.broadcast_to(y[tr].mean(0),(len(te),2)).copy()
    return pred

def stats(y,p):
    n=max(1,int(np.ceil(.1*len(y)))); top=np.argsort(y,kind='stable')[-n:]
    if np.std(p)<1e-10: return np.mean(abs(y-p)),n*n/len(y),n,y.mean(),y[top].mean()-y.mean()
    sel=np.argsort(p,kind='stable')[-n:]
    return np.mean(abs(y-p)),len(np.intersect1d(sel,top)),n,y[sel].mean(),y[top].mean()-y[sel].mean()

def run(root,cache,out):
    x,y,m=load(root,cache); s,names=segments(x,m); z,_,_=standard(x,x[:1]); step=max(1,z.shape[1]//384)
    groups=fcluster(linkage(z[:,::step],method='ward'),t=16,criterion='maxclust'); records=[]; choices=[]
    for fold,(tr,te) in enumerate(GroupKFold(5).split(x,groups=groups)):
        assert not set(groups[tr])&set(groups[te]); inner={}
        for a,b in GroupKFold(3).split(x[tr],groups=groups[tr]):
            it,iv=tr[a],tr[b]; preds=evaluate(x,s,y,it,iv)
            for name,p in preds.items():
                if name!='mean':inner.setdefault(name,[]).append([stats(y[iv,j],p[:,j]) for j in range(2)])
        preds=evaluate(x,s,y,tr,te)
        for j,trait in enumerate(['line','hybrid']):
            for family in ['snp','segment','region','paired','all']:
                pool=[k for k in inner if family=='all' or k.startswith(family)]
                for objective in ['mae','tail']:
                    def score(k):
                        a=np.array(inner[k])[:,j,:]; return a[:,0].mean() if objective=='mae' else -a[:,1].sum()/a[:,2].sum()
                    winner=min(pool,key=score); choices.append((fold,trait,family,objective,winner))
                    records.append((fold,trait,f'{family}_{objective}',len(te),*stats(y[te,j],preds[winner][:,j])))
            for name in ['mean','snp_1.0']: records.append((fold,trait,name,len(te),*stats(y[te,j],preds[name][:,j])))
        print('fold',fold,'test',len(te),flush=True)
    out.mkdir(parents=True,exist_ok=True)
    r=pd.DataFrame(records,columns=['fold','trait','model','n','mae','hits','budget','selected_mean','regret']); summary=[]
    for (trait,model),q in r.groupby(['trait','model']):
        summary.append((trait,model,np.average(q.mae,weights=q.n),q.hits.sum(),q.budget.sum(),q.hits.sum()/q.budget.sum(),np.average(q.selected_mean,weights=q.budget),np.average(q.regret,weights=q.budget)))
    summary=pd.DataFrame(summary,columns=['trait','model','mae','hits','budget','recall','selected_mean','regret'])
    r.to_csv(out/'folds.tsv',sep='\t',index=False); summary.to_csv(out/'summary.tsv',sep='\t',index=False)
    pd.DataFrame(choices,columns=['fold','trait','family','objective','winner']).to_csv(out/'choices.tsv',sep='\t',index=False)
    print('paired IDs',len(x),'segments',len(names),'groups',len(set(groups))); print(summary.to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--data-root',type=Path,required=True);p.add_argument('--cache',type=Path,help='Trusted locally decoded pickles only');p.add_argument('--out',type=Path,default=Path('research/brix_phase3/results'));a=p.parse_args();run(a.data_root,a.cache,a.out)
