from pathlib import Path
import sys,json
sys.path.append(str(Path(__file__).parent/'packages'))
import pandas as pd, numpy as np
from scipy.stats import spearmanr,wilcoxon
from sklearn.metrics import roc_auc_score,confusion_matrix,balanced_accuracy_score
root=Path(__file__).resolve().parents[1]; src=root/'MIST-Project/Results/fair_benchmark'; out=root/'投稿包/BIB_证据核实修订'; out.mkdir(exist_ok=True)
(out/'analysis').mkdir(exist_ok=True)
rows=[]
for name,f in [('TCGA held-out','exp_real_external_brca.csv'),('GSE183947','exp_gse183947_raw_counts.csv')]:
 d=pd.read_csv(src/f)
 for m in ['nb','mist','stz']:
  rows.append(dict(dataset=name,method=m,n=len(d),rmse=d['rmse_'+m].mean(),rmse_sd=d['rmse_'+m].std(),rho=d['rho_'+m].mean(),rho_sd=d['rho_'+m].std()))
 for metric in ['rmse','rho']:
  for baseline in ['nb','stz']:
   delta=d[metric+'_mist']-d[metric+'_'+baseline]
   print(name,metric,baseline,'delta',delta.mean(),'sd',delta.std(),'two-sided p',wilcoxon(delta).pvalue)
pd.DataFrame(rows).to_csv(out/'analysis/trial_summary.csv',index=False)
d=pd.read_csv(src/'external_validation/DS2_COVID_n2_detail.csv'); rr=[]
for trial,g in d.groupby('trial'):
 for m in ['nb','mist','sh']:
  x=g['logFC_'+m]; y=g.logFC_ref
  rr.append(dict(trial=trial,method=m,rmse=np.sqrt(np.mean((x-y)**2)),rho=spearmanr(x,y).statistic))
rr=pd.DataFrame(rr);rr.to_csv(out/'analysis/mismatch_recomputed_trials.csv',index=False)
print('MISMATCH FROM GENE DETAIL',rr.groupby('method')[['rmse','rho']].agg(['mean','std']).to_string())
pqa=pd.read_csv(src/'prior_quality_assessor.csv'); print('pooled AUC',roc_auc_score(pqa.mist_wins,pqa.alignment_score))
print('pqa groups',pqa.groupby('dataset').agg(n=('mist_wins','size'),positive=('mist_wins','sum'),unique_alignment=('alignment_score','nunique')).to_string())
folds=[]
for held in pqa.dataset.unique():
 train=pqa[pqa.dataset!=held];test=pqa[pqa.dataset==held]
 if train.mist_wins.nunique()<2:
  folds.append(dict(held_out=held,threshold=np.nan,n=len(test),tn=np.nan,fp=np.nan,fn=np.nan,tp=np.nan,auc=np.nan,status='not estimable: training set contains only beneficial cases'))
  continue
 # predeclared retrospective reanalysis: maximize train balanced accuracy, smallest threshold in ties
 thresholds=np.arange(0,1.001,.01)
 scores=[balanced_accuracy_score(train.mist_wins,train.alignment_score>=t) for t in thresholds]
 threshold=float(thresholds[np.argmax(scores)])
 pred=(test.alignment_score>=threshold).astype(int);tn,fp,fn,tp=confusion_matrix(test.mist_wins,pred,labels=[0,1]).ravel()
 folds.append(dict(held_out=held,threshold=threshold,n=len(test),tn=tn,fp=fp,fn=fn,tp=tp,auc=np.nan if test.mist_wins.nunique()<2 else roc_auc_score(test.mist_wins,test.alignment_score)))
pd.DataFrame(folds).to_csv(out/'analysis/retrospective_lobo.csv',index=False);print('LOBO',folds)
sens=[]
for t in [.25,.30,.35,.45,.50,.55]:
 pred=(pqa.alignment_score>=t).astype(int);tn,fp,fn,tp=confusion_matrix(pqa.mist_wins,pred,labels=[0,1]).ravel()
 sens.append(dict(threshold=t,tn=tn,fp=fp,fn=fn,tp=tp,sensitivity=tp/(tp+fn),specificity=tn/(tn+fp)))
pd.DataFrame(sens).to_csv(out/'analysis/threshold_sensitivity_legacy.csv',index=False)
try:
 import rdata
 for file in ['r10_optimization_results.rds','nature_methods_analysis.rds']:
  obj=rdata.read_rds(src/file)
  def desc(x,depth=0):
   if isinstance(x,dict):return {str(k):desc(v,depth+1) for k,v in x.items()} if depth<3 else list(x)[:12]
   if isinstance(x,pd.DataFrame): return {'shape':x.shape,'columns':list(x.columns),'head':x.head(2).to_dict(orient='records')}
   if isinstance(x,list):return {'len':len(x),'first':desc(x[0],depth+1)}
   if isinstance(x,np.ndarray):return {'shape':x.shape,'first':str(x.flat[:3])}
   return str(type(x))
  (root/'BIB_revision_work'/(file+'.json')).write_text(json.dumps(desc(obj),ensure_ascii=False,indent=2,default=str),encoding='utf-8')
  print('RDS read',file)
except Exception as e: print('RDS ERROR',repr(e))
