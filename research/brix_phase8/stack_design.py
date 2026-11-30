"""Exact independent-locus single-line marker-assisted selfing optimizer.
Conditional on viable F1 heterozygous at k unlinked desired loci; other targets
fixed. Perfect genotyping, no fertility/viability/seed losses or linkage.
Run: python stack_design.py output_dir
"""
import math, functools, sys
from pathlib import Path
import numpy as np,pandas as pd
@functools.lru_cache(None)
def transition(k,n):
    if k==0:return (1.,)
    if n==0:return tuple([0.]*(k+1))
    p=np.array([math.comb(k,h)*(.5**h)*(.25**(k-h)) for h in range(k+1)])
    c=np.cumsum(p);prev=np.r_[0,c[:-1]]
    v=np.exp(n*np.log1p(-prev))-np.exp(n*np.log1p(-c))
    assert np.all(v>=-1e-12) and abs(v.sum()-(1-(1-.75**k)**n))<1e-10
    return tuple(v)
@functools.lru_cache(None)
def plan(k,budget,generations):
    if k==0:return (1.,0)
    if budget==0 or generations==0:return (0.,0)
    if generations==1:return (transition(k,budget)[0],budget)
    best=(-1.,0)
    for n in range(1,budget+1):
        v=transition(k,n)
        success=sum(p*plan(h,budget-n,generations-1)[0] for h,p in enumerate(v))
        if success>best[0]+1e-12:best=(success,n)
    return best
def main(out):
    out=Path(out);out.mkdir(exist_ok=True,parents=True);rows=[]
    for k in range(1,9):
        for n in (24,48,96,192):
            for g in (1,2,3,4):
                p,first=plan(k,n,g);rows.append((k,n,g,p,first,math.ceil(math.log(.05)/math.log1p(-.25**k))))
                if g>1:assert p+1e-10>=plan(k,n,g-1)[0]
    t=pd.DataFrame(rows,columns=['segregating_loci','total_plants','max_self_generations','success_probability','first_generation_plants','one_generation_n95']);t.to_csv(out/'stack_budget.tsv',sep='\t',index=False)
    rng=np.random.default_rng(8);N=20000;res=[]
    for k,n,g in [(3,48,2),(4,48,3),(5,96,3),(6,96,4)]:
        success=0
        for _ in range(N):
            h,rem,gen=k,n,g
            while h and rem and gen:
                _,m=plan(h,rem,gen);v=transition(h,m);p=np.r_[v,max(0,1-sum(v))];p/=p.sum();q=rng.choice(len(p),p=p)
                if q>h:break
                h=q;rem-=m;gen-=1
            success+=h==0
        exact=plan(k,n,g)[0];est=success/N;assert abs(exact-est)<.015;res.append((k,n,g,exact,est,N))
    pd.DataFrame(res,columns=['loci','plants','generations','exact','monte_carlo','replicates']).to_csv(out/'stack_validation.tsv',sep='\t',index=False)
if __name__=='__main__':main(sys.argv[1])
