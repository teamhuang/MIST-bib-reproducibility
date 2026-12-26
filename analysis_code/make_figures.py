from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve,roc_auc_score
root=Path(__file__).resolve().parents[1];out=root/'投稿包/BIB_证据核实修订';src=root/'MIST-Project/Results/fair_benchmark';figdir=out/'figures';figdir.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'Arial','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
colors=['#0072B2','#D55E00','#009E73','#CC79A7','#E69F00','#56B4E9']
def save(fig,name):
 fig.savefig(figdir/(name+'.png'),dpi=300,bbox_inches='tight');fig.savefig(figdir/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
def title(ax,s):ax.set_title(s,loc='left',weight='bold',fontsize=11)
def bars(ax,labels,means,sd=None):
 ax.bar(np.arange(len(labels)),means,yerr=sd,capsize=3,color=[colors[i%6] for i in range(len(labels))]);ax.set_xticks(np.arange(len(labels)),labels,rotation=30,ha='right')
s=pd.read_csv(out/'analysis/seqc_recomputed_split_metrics.csv');r=pd.read_csv(out/'analysis/seqc_saved_gene_estimates.csv.gz');order=['mist_mixture','zeroprior','shuffled','nb','apeglm','ashr'];names=['MIST','Zero prior','Shuffled prior','NB-Wald','apeglm','ashr']
fig,axes=plt.subplots(2,2,figsize=(10,7.8),layout='constrained')
for ax,metric,sub,label in [(axes[0,0],'rmse','ERCC','a  ERCC-labeled subset'),(axes[0,1],'rmse','all','b  All saved features'),(axes[1,0],'rho','ERCC','c  ERCC-labeled rank correlation')]:
 a=s[s.subset==sub].groupby('method')[metric].agg(['mean','std']).loc[order];bars(ax,names,a['mean'],a['std']);title(ax,label);ax.set_ylabel('RMSE (log2FC)' if metric=='rmse' else 'Spearman correlation')
ax=axes[1,1];h=r[(r.split==1)&r.is_ercc]
for c,m,l in [(colors[0],'lfc_mist_mixture','MIST'),(colors[3],'lfc_nb','NB-Wald')]:ax.scatter(h.truth_logFC,h[m],s=7,alpha=.35,color=c,label=l,rasterized=True)
lim=[min(h.truth_logFC.min(),h.lfc_nb.min()),max(h.truth_logFC.max(),h.lfc_nb.max())];ax.plot(lim,lim,'k--',lw=.8);ax.set_xlabel('Saved reference log2FC');ax.set_ylabel('Estimated log2FC');ax.legend(frameon=False);title(ax,'d  Saved split 1 estimates')
fig.suptitle('SEQC-labeled saved results: 10 splits; mean ± SD\nERCC identity and concentration-based truth require reconciliation',fontsize=12)
save(fig,'Figure_1')
fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
for row,f,dataset in [(0,'exp_real_external_brca.csv','TCGA BRCA held-out'),(1,'exp_gse183947_raw_counts.csv','GSE183947')]:
 d=pd.read_csv(src/f)
 for col,metric in enumerate(['rmse','rho']):
  ax=axes[row,col];values=d[[metric+'_'+m for m in ['nb','mist','stz']]].to_numpy()
  for vals in values: ax.plot(range(3),vals,color='#aaaaaa',alpha=.45,lw=.7)
  for j in range(3):ax.scatter(np.full(len(d),j),values[:,j],color=colors[j],s=14,zorder=2)
  ax.errorbar(range(3),values.mean(0),yerr=values.std(0,ddof=1),fmt='ks',capsize=4,ms=5,zorder=3)
  ax.set_xticks(range(3),['NB-Wald','MIST','Shrink-to-zero']);ax.set_ylabel('RMSE (log2FC)' if metric=='rmse' else 'Spearman correlation');title(ax,f'{chr(97+row*2+col)}  {dataset}')
fig.suptitle('Twenty saved 2-vs-2 trials per cohort; black squares show mean ± SD',fontsize=12);save(fig,'Figure_2')
fig,axes=plt.subplots(2,2,figsize=(10,7.5),layout='constrained')
d=pd.read_csv(out/'analysis/mismatch_recomputed_trials.csv')
for ax,metric,letter in [(axes[0,0],'rmse','a'),(axes[0,1],'rho','b')]:
 q=d.groupby('method')[metric].agg(['mean','std']).loc[['nb','mist','sh']];bars(ax,['NB-Wald','MIST','Shrink-to-zero'],q['mean'],q['std']);title(ax,letter+'  GTEx BLOOD → GSE152418');ax.set_ylabel('RMSE (log2FC)' if metric=='rmse' else 'Spearman correlation')
ax=axes[1,0]
for x,y,label in [(.4692704328776794,1.6031227926841918-2.513734107188288,'TCGA held-out'),(.2885846528477084,.9609862242819963-1.0981582605916773,'GSE183947'),(.12,.672259-.356762,'GTEx BLOOD mismatch')]:
 ax.scatter(x,y,s=45);ax.annotate(label,(x,y),xytext=(5,7),textcoords='offset points',fontsize=9)
ax.axhline(0,c='grey',lw=.7)
for t in [.25,.30,.35]:ax.axvline(t,c='grey',ls='--',lw=.7)
ax.set_xlim(.05,.65);ax.set_ylim(-1.1,.6);ax.set_xlabel('Reported alignment score');ax.set_ylabel('RMSE(MIST) − RMSE(NB-Wald)');title(ax,'c  Three reported cohort summaries')
p=pd.read_csv(src/'prior_quality_assessor.csv');fpr,tpr,_=roc_curve(p.mist_wins,p.alignment_score);ax=axes[1,1];ax.plot(fpr,tpr,color=colors[0],label=f'Pooled descriptive AUC = {roc_auc_score(p.mist_wins,p.alignment_score):.3f}');ax.plot([0,1],[0,1],'k--',lw=.7);ax.set_xlabel('False-positive rate');ax.set_ylabel('True-positive rate');ax.legend(loc='lower right',fontsize=8,frameon=False);title(ax,'d  Legacy diagnostic table');ax.text(.42,.3,'Single-class held-out folds\nNo validated LOBO AUC',transform=ax.transAxes,fontsize=9)
save(fig,'Figure_3')
# Ancillary comparison is shown without discarding unfavorable results.
d=pd.read_csv(src/'exp_mashr_limma_summary.csv');print('mash columns',list(d.columns))
fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for ax,metric,letter in [(axes[0],'rmse_mean','a'),(axes[1],'jaccard_mean','b')]:
 if metric not in d:metric='top100_jaccard_mean' if 'top100_jaccard_mean' in d else 'top100_jaccard'
 if metric not in d:
  raw=pd.read_csv(src/'exp_mashr_limma.csv');q=raw.groupby('method')['rmse' if letter=='a' else 'top100_jaccard'].mean()
 else:q=d.groupby('method')[metric].mean()
 bars(ax,q.index,q.values);title(ax,letter+'  Cross-cancer saved comparison');ax.set_ylabel('Mean RMSE' if letter=='a' else 'Mean top-100 Jaccard')
save(fig,'Supplementary_Figure_1')
d=pd.read_csv(src/'exp_penalty_order_summary.csv');print('penalty',d.head().to_string())
fig,ax=plt.subplots(figsize=(7,4),layout='constrained')
if {'penalty_order','mismatch','mse_ratio_mean'}<=set(d):
 for p,g in d.groupby('penalty_order'):
  ax.plot(g.mismatch,g.mse_ratio_mean,marker='o',label=f'Penalty order {p}')
  ax.fill_between(g.mismatch,g.mse_ratio_mean-g.mse_ratio_sd,g.mse_ratio_mean+g.mse_ratio_sd,alpha=.15)
 ax.axhline(1,color='grey',ls='--',lw=.8);ax.set_xlabel('Prior mismatch strength');ax.set_ylabel('MSE(MIST) / MSE(NB-Wald)');ax.legend(frameon=False);title(ax,'Penalty order simulation: mean ± SD')
else:
 # Export source table for explicit column selection in next step.
 ax.axis('off');ax.text(.05,.5,'See source penalty-order summary',transform=ax.transAxes)
save(fig,'Supplementary_Figure_2')
d=pd.read_csv(src/'exp_mahalanobis_summary.csv');fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for ax,metric,letter in [(axes[0],'rmse_mean','a'),(axes[1],'rho_mean','b')]:
 for i,(m,g) in enumerate(d.groupby('metric')):ax.plot(g.alignment,g[metric],marker='o',label=m,color=colors[i%6])
 ax.set_xlabel('Simulation alignment parameter');ax.set_ylabel('RMSE' if letter=='a' else 'Spearman correlation');title(ax,letter+'  Distance metric comparison')
axes[1].legend(frameon=False,fontsize=8);save(fig,'Supplementary_Figure_3')
