"""Cross-chromosome interactions: nested paired-parent evaluation."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[key]='2'
from pathlib import Path
import argparse, sys
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from sklearn.model_selection import GroupKFold
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'brix_phase3'))
from paired import load, standard, segments, kernel, fit, stats

def candidates(s,names,g):
    hi=s>=1.75; lo=s<=.25
    H=hi.astype(np.int32); L=lo.astype(np.int32)
    ok=(H.T@H>=8)&(H.T@L>=8)&(L.T@H>=8)&(L.T@L>=8)
    ch=np.array([n.split(':')[0] for n in names]); aa,bb=np.where(np.triu(ok,1)&(ch[:,None]!=ch[None,:]))
    pairs=[]
    for a,b in zip(aa,bb):
        cells=[hi[:,a]&hi[:,b],hi[:,a]&lo[:,b],lo[:,a]&hi[:,b],lo[:,a]&lo[:,b]]
        if min(len(np.unique(g[c])) for c in cells)>=2: pairs.append((a,b))
    return np.array(pairs,dtype=int).reshape(-1,2)

def predict(x,s,names,y,g,tr,te):
    a,b,_=standard(x[tr],x[te]); q,w,keep=standard(s[tr],s[te]); nm=names[keep]; raw=s[tr][:,keep]
    k,v=kernel(a,b); score=q.T@((y[tr]-y[tr].mean(0))/y[tr].std(0))/len(tr)
    ix=np.argsort(np.max(abs(score),axis=1))[-12:]; kr,vr=kernel(q[:,ix],w[:,ix]); k=.75*k+.25*kr; v=.75*v+.25*vr
    pairs=candidates(raw,nm,g[tr]); pred={}; diag={'supported_pairs':len(pairs),'top_pairs':[]}
    if len(pairs):
        a1,b1=pairs.T; ia=q[:,a1]*q[:,b1]; ib=w[:,a1]*w[:,b1]
        residual=y[tr]-fit(k,k,y[tr],1.); ia,ib,ik=standard(ia,ib); pairs=pairs[ik]
        r=ia.T@(residual/np.maximum(residual.std(0),1e-8))/len(tr)
        order=np.argsort(np.max(abs(r),axis=1)); diag['top_pairs']=[f'{nm[a]} x {nm[b]}' for a,b in pairs[order[-5:]]]
    for pen in [.1,1.,5.]:
        pred[f'add_{pen}']=fit(k,v,y[tr],pen)
        if len(pairs):
            for top in [8,32]:
                sel=order[-top:]; ke,ve=kernel(ia[:,sel],ib[:,sel])
                for mix in [.1,.35]: pred[f'epi{top}_{mix}_{pen}']=fit((1-mix)*k+mix*ke,(1-mix)*v+mix*ve,y[tr],pen)
        pred[f'poly_{pen}']=fit(.8*k+.2*k*k,.8*v+.2*v*v,y[tr],pen)
    return pred,diag

def run(root,cache,out):
    x,y,m=load(root,cache); s,names=segments(x,m); z,_,_=standard(x,x[:1]); step=max(1,z.shape[1]//384)
    groups=fcluster(linkage(z[:,::step],method='ward'),t=16,criterion='maxclust'); results=[]; diagnostics=[]
    for fold,(tr,te) in enumerate(GroupKFold(5).split(x,groups=groups)):
        inner={}
        for a,b in GroupKFold(3).split(x[tr],groups=groups[tr]):
            it,iv=tr[a],tr[b]; p,_=predict(x,s,names,y,groups,it,iv)
            for key,val in p.items(): inner.setdefault(key,[]).append([stats(y[iv,j],val[:,j]) for j in range(2)])
        pred,diag=predict(x,s,names,y,groups,tr,te); diagnostics.append((fold,diag['supported_pairs'],'; '.join(diag['top_pairs'])))
        for j,trait in enumerate(['line','hybrid']):
            for fam in ['add','epi','poly','all']:
                pool=[k for k in inner if k in pred and len(inner[k])==3 and (fam=='all' or k.startswith(fam))]
                if not pool: continue
                for obj in ['mae','tail']:
                    def loss(k):
                        a=np.array(inner[k])[:,j,:]; return a[:,0].mean() if obj=='mae' else -a[:,1].sum()/a[:,2].sum()
                    winner=min(pool,key=loss); results.append((fold,trait,f'{fam}_{obj}',winner,len(te),*stats(y[te,j],pred[winner][:,j])))
        print('fold',fold,diag,flush=True)
    out.mkdir(parents=True,exist_ok=True)
    r=pd.DataFrame(results,columns=['fold','trait','model','winner','n','mae','hits','budget','selected_mean','regret']); r.to_csv(out/'folds.tsv',sep='\t',index=False)
    rows=[]
    for (t,mod),q in r.groupby(['trait','model']): rows.append((t,mod,len(q),np.average(q.mae,weights=q.n),q.hits.sum(),q.budget.sum(),q.hits.sum()/q.budget.sum(),np.average(q.selected_mean,weights=q.budget)))
    summ=pd.DataFrame(rows,columns=['trait','model','folds','mae','hits','budget','recall','selected_mean']); summ.to_csv(out/'summary.tsv',sep='\t',index=False); print(summ.to_string(index=False))
    pd.DataFrame(diagnostics,columns=['fold','supported_pairs','top_pairs']).to_csv(out/'support.tsv',sep='\t',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--data-root',type=Path,required=True);p.add_argument('--cache',type=Path);p.add_argument('--out',type=Path,default=Path('research/brix_phase4/results'));a=p.parse_args();run(a.data_root,a.cache,a.out)
