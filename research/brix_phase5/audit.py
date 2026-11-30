"""D03 exploratory reanalysis; uses native genotype files and earlier seed-screen phenotype export."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']: os.environ[k]='2'
import argparse
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import solve
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from sklearn.metrics import average_precision_score,r2_score
from sklearn.linear_model import Ridge
from xgboost import XGBRegressor

def standard(a,b):
 n=np.isfinite(a).sum(0);mu=np.divide(np.nansum(a,0),n,out=np.zeros(a.shape[1]),where=n>0);aa=np.nan_to_num(a-mu);sd=np.sqrt((aa**2).sum(0)/np.maximum(n,1));keep=(n>=.7*len(a))&(sd>.08);return aa[:,keep]/sd[keep],np.nan_to_num(b[:,keep]-mu[keep])/sd[keep],keep

def kernel(a,b):return a@a.T/a.shape[1],b@a.T/a.shape[1]
def fit(k,v,y,p):return y.mean(0)+v@solve(k+np.eye(len(k))*p,y-y.mean(0),assume_a='pos')
def load(inp,seed):
 d=pd.read_csv(inp/'D03_introgression_calls.tsv.gz',sep='\t',index_col=0);m=pd.read_csv(inp/'D03_markers.tsv',sep='\t');r=pd.read_csv(inp/'genotype_samples.tsv',sep='\t',dtype=str);s=pd.read_csv(seed)
 assert np.array_equal(d.columns.astype(str),m.marker.astype(str));rep=d.index.duplicated(keep=False);print('duplicate genotype rows',rep.sum(),'IDs',d.index[rep].nunique(),flush=True);d=d.loc[~rep]
 good=set(r.loc[r.source_id.eq('D03')&~r.match_evidence.str.startswith(('Repeated','Native genotype ID only'),na=True),'accession_id']);q=s[s.study.eq('D03')&s.study_material_id.isin(good)&s.Brix_mean.notna()&s.study_material_id.isin('D03:'+d.index.astype(str))].set_index('study_material_id').sort_index();assert q.index.is_unique and q.Brix_observations.eq(1).all() and len(q)==1127
 x=d.loc[q.index.str[4:]].replace({1:0,3:2}).to_numpy(np.float32);x[~np.isin(x,[0,2])]=np.nan;y=q.Brix_mean.to_numpy();print('matched',len(y),'missing',np.isnan(x).mean(),'unique marker patterns',np.unique(np.nan_to_num(x,nan=-1).T,axis=0).shape[0],flush=True)
 lab=np.array([f'{c}:{int(p//5)}' for c,p in zip(m.chromosome,m.genetic_position_cM)]);seg=[]
 for l in np.unique(lab):
  a=x[:,lab==l];n=np.isfinite(a).sum(1);seg.append(np.divide(np.nansum(a,1),n,out=np.full(len(x),np.nan),where=n>0))
 return x,np.array(seg).T,y,m

def predict(x,s,y,m,tr,te,outer=False):
 a,b,keep=standard(x[tr],x[te]);u,w,_=standard(s[tr],s[te]);k,v=kernel(a,b);ks,vs=kernel(u,w);yy=y[tr];pred={'mean':np.full(len(te),yy.mean())};score={}
 burden=np.nanmean(x,1);pred['donor_burden']=Ridge(alpha=.01).fit(burden[tr,None],yy).predict(burden[te,None]);ch=m.chromosome.to_numpy()[keep];pairs=[kernel(a[:,ch==c],b[:,ch==c]) for c in np.unique(ch)];kc=sum(g[0] for g in pairs)/len(pairs);vc=sum(g[1] for g in pairs)/len(pairs)
 _,ix=np.unique(np.nan_to_num(x[tr][:,keep],nan=-1).T,axis=0,return_index=True);kd,vd=kernel(a[:,ix],b[:,ix]);ix=np.argsort(np.abs(u.T@(yy-yy.mean())/len(tr)))[-12:];kr,vr=kernel(u[:,ix],w[:,ix]);reg=(.75*k+.25*kr,.75*v+.25*vr)
 for name,(g,h) in {'SNP':(k,v),'unique_SNP':(kd,vd),'segment':(ks,vs),'chrom_balanced':(kc,vc),'regional':reg,'segment_poly':(.8*ks+.2*ks**2,.8*vs+.2*vs**2)}.items():
  for p in [.3,1.,3.]:pred[f'{name}_{p}']=fit(g,h,yy,p)
 for name,(g,h) in {'SNP':(k,v),'segment':(ks,vs),'regional':reg}.items():
  for t in [8,9,10]:score[f'{name}_threshold_{t}']=fit(g,h,(yy>=t).astype(float),1.)
  score[f'{name}_ordinal']=fit(g,h,np.column_stack([(yy>=t).astype(float) for t in [7,8,9,10]]),1.).mean(1)
 if outer:
  j=np.linspace(0,a.shape[1]-1,min(384,a.shape[1]),dtype=int);settings=dict(n_estimators=120,max_depth=2,learning_rate=.05,n_jobs=2,subsample=.85,colsample_bytree=.65,reg_lambda=8,random_state=934);pred['XGB_baseline']=XGBRegressor(**settings).fit(a[:,j],yy).predict(b[:,j]);pred['XGB_segment']=XGBRegressor(**settings).fit(u,yy).predict(w)
 return pred,score

def top(v,n):
 cutoff=np.sort(v)[-n];w=(v>cutoff).astype(float);ties=v==cutoff;w[ties]=(n-w.sum())/ties.sum();return w

def select(y,p):
 n=int(np.ceil(len(y)*.1));w=top(p,n);return n,w@y,w@top(y,n),w@(y>=10),n*y.mean(),top(y,n)@y

def main(a):
 x,s,y,m=load(a.inputs,a.seed);z,_,_=standard(x,x[:1]);groups=fcluster(linkage(z[:,::max(1,z.shape[1]//384)],method='ward'),t=16,criterion='maxclust');records=[];support=[];choices=[];sel=[]
 for f,(tr,te) in enumerate(GroupKFold(5).split(x,groups=groups)):
  oof={};gain={}
  for i,j in GroupKFold(3).split(x[tr],groups=groups[tr]):
   it,iv=tr[i],tr[j];p,q=predict(x,s,y,m,it,iv)
   for name,v in {**p,**q}.items():
    oof.setdefault(name,np.full(len(tr),np.nan))[j]=v;n,tot,*_=select(y[iv],v);gain.setdefault(name,[]).append(tot/n-y[iv].mean())
  p,q=predict(x,s,y,m,tr,te,True);best=min((k for k in p if k in oof),key=lambda k:np.mean(abs(oof[k]-y[tr])));selbest=max((k for k in p if k in gain),key=lambda k:np.mean(gain[k]));rankbest=max(gain,key=lambda k:np.mean(gain[k]));p['nested_MAE']=p[best];p['nested_selection']=p[selbest];q['nested_rank']={**p,**q}[rankbest];cal=Ridge(alpha=1).fit(oof[best][:,None],y[tr]);p['nested_calibrated']=cal.predict(p[best][:,None]);choices.append((f,best,selbest,rankbest,cal.coef_[0]));support.append((f,len(tr),len(te),(y[tr]>=10).sum(),(y[te]>=10).sum(),(y[tr]>=12).sum(),(y[te]>=12).sum(),y[tr].max(),y[te].max(),(y[te]>y[tr].max()).sum()))
  for kind,dd in [('Brix',p),('ranking',q)]:
   for name,v in dd.items():
    sel.append((f,name,kind,*select(y[te],v)));records.extend((f,groups[j],name,kind,j,y[j],vv) for j,vv in zip(te,v))
  print('fold',f,'test',len(te),'choices',choices[-1],flush=True)
 df=pd.DataFrame(records,columns=['fold','group','model','kind','id','actual','pred']);sf=pd.DataFrame(sel,columns=['fold','model','kind','budget','sum','hits','hits10','random','oracle']);out=a.out;out.mkdir(parents=True,exist_ok=True);sm=[]
 for (name,kind),q in df.groupby(['model','kind']):
  p=q.pred.to_numpy();yy=q.actual.to_numpy();r=q.groupby('fold').pred.rank(pct=True).to_numpy() if kind=='ranking' else p;b=sf[sf.model.eq(name)];n=b.budget.sum();sm.append((name,kind,np.mean(abs(yy-p)) if kind=='Brix' else np.nan,r2_score(yy,p) if kind=='Brix' else np.nan,spearmanr(yy,r).statistic,b.hits.sum()/n,b['sum'].sum()/n,(b['sum'].sum()-b.random.sum())/n,b.hits10.sum(),average_precision_score(yy>=10,r),p.max() if kind=='Brix' else np.nan))
 sm=pd.DataFrame(sm,columns=['model','kind','MAE','R2','rho','recall','selected_mean','gain','hits10','AP10','max_pred']);sm.to_csv(out/'metrics.tsv',sep='\t',index=False);sf.to_csv(out/'fold_selection.tsv',sep='\t',index=False);pd.DataFrame(support,columns=['fold','train','test','train_ge10','test_ge10','train_ge12','test_ge12','train_max','test_max','above_train_max']).to_csv(out/'support.tsv',sep='\t',index=False);pd.DataFrame(choices,columns=['fold','MAE','selection','rank','calibration_slope']).to_csv(out/'choices.tsv',sep='\t',index=False)
 rows=[]
 for name in ['XGB_baseline','SNP_1.0','nested_MAE','nested_calibrated','nested_selection']:
  q=df[df.model.eq(name)].copy()
  for col in ['pred','actual']:
   q['bin']=pd.qcut(q[col],10,duplicates='drop')
   for i,(_,b) in enumerate(q.groupby('bin',observed=True)):rows.append((name,col,i+1,len(b),b.actual.mean(),b.pred.mean(),(b.pred-b.actual).mean()))
 pd.DataFrame(rows,columns=['model','bin_by','bin','n','actual_mean','pred_mean','bias']).to_csv(out/'calibration.tsv',sep='\t',index=False)
 wide=df[df.kind.eq('Brix')].pivot(index=['id','group','actual'],columns='model',values='pred').reset_index();rng=np.random.default_rng(61);boot=[]
 for name in ['nested_MAE','nested_calibrated','nested_selection','unique_SNP_1.0','regional_1.0']:
  diff=abs(wide[name]-wide.actual)-abs(wide.XGB_baseline-wide.actual);b=pd.DataFrame({'group':wide.group,'d':diff}).groupby('group').d.agg(['sum','count']);i=rng.integers(0,len(b),(4000,len(b)));v=b['sum'].to_numpy()[i].sum(1)/b['count'].to_numpy()[i].sum(1);boot.append((name,diff.mean(),*np.quantile(v,[.025,.975])))
 pd.DataFrame(boot,columns=['model','diff_MAE_vs_XGB','low','high']).to_csv(out/'bootstrap.tsv',sep='\t',index=False)
 print(sm.sort_values('MAE').head(10).to_string(index=False));print(sm.sort_values('gain',ascending=False).head(12).to_string(index=False));print(pd.read_csv(out/'support.tsv',sep='\t').to_string(index=False))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--seed',type=Path,required=True);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
