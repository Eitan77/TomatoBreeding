"""Negative-control and single-extreme influence audit (fixed genomic ridge)."""
import argparse
from pathlib import Path
from audit import load,standard,kernel,top
import numpy as np,pandas as pd
from scipy.linalg import solve
from scipy.cluster.hierarchy import linkage,fcluster
from sklearn.model_selection import GroupKFold

def main(a):
 x,s,y,m=load(a.inputs,a.seed);z,_,_=standard(x,x[:1]);g=fcluster(linkage(z[:,::max(1,z.shape[1]//384)],method='ward'),t=16,criterion='maxclust');rng=np.random.default_rng(20261130);nperm=300;ys=np.tile(y[:,None],(1,nperm+1));
 for b in np.unique(g):
  ids=np.where(g==b)[0]
  for p in range(1,nperm+1):ys[ids,p]=rng.permutation(y[ids])
 agg=np.zeros((nperm+1,3));influence=[];groups=[]
 for f,(tr,te) in enumerate(GroupKFold(5).split(x,groups=g)):
  a0,b,_=standard(x[tr],x[te]);k,v=kernel(a0,b);mat=k+np.eye(len(tr));tr_y=ys[tr];pred=tr_y.mean(0)+v@solve(mat,tr_y-tr_y.mean(0),assume_a='pos');n=int(np.ceil(len(te)*.1));
  for p in range(nperm+1):
   yy=ys[te,p];w=top(pred[:,p],n);agg[p]+=[w@yy-n*yy.mean(),w@top(yy,n),n]
  # Omit the single highest phenotype in training, retaining exactly the same fold test set.
  if y.max() in y[tr]:
   keep=y[tr]<y.max();ta=tr[keep];aa,bb,_=standard(x[ta],x[te]);kk,vv=kernel(aa,bb);p2=y[ta].mean()+vv@solve(kk+np.eye(len(ta)),y[ta]-y[ta].mean(),assume_a='pos');diff=p2-pred[:,0];influence.append((f,len(te),np.mean(abs(diff)),np.max(abs(diff)),np.mean(abs(p2-y[te]))-np.mean(abs(pred[:,0]-y[te]))))
  for b in np.unique(g[te]):groups.append((f,b,(g[te]==b).sum(),(y[te][g[te]==b]>=10).sum(),(y[te][g[te]==b]>=12).sum()))
 gains=agg[:,0]/agg[:,2];rec=agg[:,1]/agg[:,2];print('gain',gains[0],'placebo gain quantiles',np.quantile(gains[1:],[.025,.5,.975]),'exceedance',(1+(gains[1:]>=gains[0]).sum())/(nperm+1));print('recall',rec[0],'placebo recall quantiles',np.quantile(rec[1:],[.025,.5,.975]));out=a.out;out.mkdir(parents=True,exist_ok=True);pd.DataFrame({'run':np.arange(nperm+1),'gain':gains,'recall':rec}).to_csv(out/'negative_control.tsv',sep='\t',index=False);pd.DataFrame(influence,columns=['fold','n','mean_abs_prediction_change','max_abs_prediction_change','MAE_change']).to_csv(out/'single_extreme_influence.tsv',sep='\t',index=False);pd.DataFrame(groups,columns=['fold','group','n','ge10','ge12']).to_csv(out/'groups.tsv',sep='\t',index=False)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--seed',type=Path,required=True);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
