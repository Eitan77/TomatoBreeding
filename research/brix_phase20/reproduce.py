"""Phase 20 fixed kernel-ridge experiments; equivalent Python port.
Run from repository root: python research/brix_phase20/reproduce.py
Requires numpy, pandas, scipy. Reads the committed ZIP in place.
"""
import math, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import solve
from scipy.stats import spearmanr

ROOT=Path(__file__).resolve().parents[2]
Z=zipfile.ZipFile(ROOT/'data/tomato/tomato_offspring_and_sugar_data.zip')
def table(name):
    with Z.open('tables/'+name+'.csv') as f:
        return pd.read_csv(f, dtype={'id':str, 'ID':str})
def top(p,k):
    c=np.sort(p)[-k]; w=(p>c).astype(float); ties=p==c
    w[ties]=(k-w.sum())/ties.sum()
    return w
def summarize(y,p):
    n=len(y); k=math.ceil(.2*n); w=top(p,k)
    rho=spearmanr(y,p).statistic if np.ptp(p)>0 else np.nan
    return n,k,np.abs(y-p).sum(),rho,w@y-k*y.mean(),w@top(y,k)
def fit(K,H,y):
    return y.mean()+H@solve(K+np.eye(len(y)),y-y.mean(),assume_a='pos')
def kernel(X,tr,te,weights=None):
    A=X[tr]; B=X[te]; valid=np.isfinite(A)
    mu=np.nanmean(A,axis=0); sd=np.nanstd(A,axis=0)
    keep=(valid.mean(0)>=.8)&(sd>1e-8)
    A=np.nan_to_num((A[:,keep]-mu[keep])/sd[keep])
    B=np.nan_to_num((B[:,keep]-mu[keep])/sd[keep])
    w=np.ones(keep.sum()) if weights is None else weights[keep]
    w=w/w.sum()
    return (A*w)@A.T,(B*w)@A.T
def balanced(clusters):
    folds=[[] for _ in range(5)]
    for cl in sorted(clusters,key=len,reverse=True):
        j=min(range(5),key=lambda j:len(folds[j]))
        folds[j].extend(cl)
    return [np.array(f,dtype=int) for f in folds]
state=271828
def shuffle(idx):
    global state
    a=list(idx)
    for i in range(len(a)-1,0,-1):
        state=(state*1664525+1013904223)&0xffffffff
        j=int(state/4294967296*(i+1));a[i],a[j]=a[j],a[i]
    return [np.array(a[i::5]) for i in range(5)]
rows=[]
def record(panel,protocol,trait,model,y,p):
    rows.append((panel,protocol,trait,model,*summarize(y,p)))
def koralik():
    t=table('koralik_f2_traits');g=table('koralik_f2_markers').set_index('id')
    mp=table('koralik_marker_map').set_index('marker')
    X=g.loc[t.id].replace({'AA':0,'AB':1,'BB':2,'-':np.nan}).to_numpy(float)
    D=np.where(np.isfinite(X),(X==1).astype(float),np.nan)
    ch=mp.loc[g.columns].chromosome.to_numpy()
    w=np.array([1/np.sum(ch==c) for c in ch])
    Y=t[['wise_fruit_brix','tunnel_fruit_brix']].apply(pd.to_numeric,errors='coerce').to_numpy(float).T
    idx=np.arange(len(X))
    dist=np.nan_to_num(np.abs(X[:,None,:]-X[None,:,:])).mean(2)
    seeds=[0]
    for _ in range(9):
        d=dist[:,seeds].min(1);d[seeds]=-1
        seeds.append(int(np.argmax(d)))
    cluster=dist[:,seeds].argmin(1)
    folds=balanced([idx[cluster==i].tolist() for i in range(10)])
    for protocol,fs in [('genetic groups',folds),('random plants',shuffle(idx))]:
        for te0 in fs:
            tr0=np.setdiff1d(idx,te0)
            for j,env in enumerate(['WISE','Tunnel']):
                for mode,src in [('same environment',j),('other environment',1-j)]:
                    tr=tr0[np.isfinite(Y[src,tr0])]
                    te=te0[np.isfinite(Y[j,te0])]
                    y=Y[src,tr];a=Y[j,te]
                    K,H=kernel(X,tr,te);KD,HD=kernel(D,tr,te)
                    KC,HC=kernel(X,tr,te,w)
                    models={'mean':np.full(len(te),y.mean()),
                            'additive':fit(K,H,y),
                            'add+dom':fit(.75*K+.25*KD,.75*H+.25*HD,y),
                            'chr balanced':fit(KC,HC,y)}
                    for name,p in models.items():
                        record('Koralik',protocol,env+' '+mode,name,a,p)
def xu():
    x=table('xu_sugar_and_haplotypes')
    h=[c for c in x if c.startswith('Haplotype')]
    keep=x.Group.eq('Cultivated')&x[h].apply(lambda c:c.str.startswith('Hap',na=False)).all(axis=1)
    q=x[keep].reset_index(drop=True)
    T=q[h].to_numpy();A=q[['SSC (%)','Glucose (mg/g)','Fructose (mg/g)']].to_numpy(float)
    A=np.c_[A,A[:,1]+A[:,2]]; idx=np.arange(len(A))
    profiles={}
    for i,r in enumerate(T):profiles.setdefault(tuple(r),[]).append(i)
    for protocol,fs in [('held haplotype profiles',balanced(list(profiles.values()))),('random accessions',shuffle(idx))]:
        for te in fs:
            tr=np.setdiff1d(idx,te)
            for name,cols,inter in [('transporters',[0,1],False),('other four',[2,3,4,5],False),('all six',list(range(6)),False),('all six interaction',list(range(6)),True)]:
                U=T[:,cols];M=(U[:,None,:]==U[None,:,:]).mean(2)
                if inter:M=.5*M+.5*M*M
                K=M[np.ix_(tr,tr)];H=M[np.ix_(te,tr)]
                for j,trait in enumerate(['Brix','glucose','fructose','total hexose']):
                    y=A[tr,j];a=A[te,j]
                    record('Xu',protocol,trait,name,a,fit(K,H,y))
                    if name=='transporters':record('Xu',protocol,trait,'mean',a,np.full(len(te),y.mean()))
if __name__=='__main__':
    koralik();xu()
    df=pd.DataFrame(rows,columns=['panel','protocol','trait','model','n','k','ae','rho','gain','hits'])
    summary=[]
    for keys,g in df.groupby(['panel','protocol','trait','model']):
        summary.append((*keys,g.n.sum(),g.ae.sum()/g.n.sum(),g.rho.mean(),g.gain.sum()/g.k.sum(),g.hits.sum()/g.k.sum()))
    out=pd.DataFrame(summary,columns=['panel','protocol','trait','model','n','MAE','rho','gain','recall'])
    print(out.round(3).to_string(index=False))
