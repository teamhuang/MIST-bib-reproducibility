from pathlib import Path
import sys
sys.path.append(str(Path(__file__).parent/'packages'))
import rdata,numpy as np,pandas as pd
from scipy.stats import spearmanr
root=Path(__file__).resolve().parents[1];src=root/'MIST-Project/Results/fair_benchmark';out=root/'投稿包/BIB_证据核实修订/analysis'
obj=rdata.read_rds(src/'r10_optimization_results.rds');d=obj['all_results'];print('keys',list(obj));print('split groups',d.groupby('split').size());print('ERCC counts',d.groupby('split').is_ercc.sum());print('truth unique',d[d.is_ercc].truth_logFC.nunique())
rows=[]
for (split),g in d.groupby('split'):
 for subset in ['all','ERCC']:
  h=g if subset=='all' else g[g.is_ercc]
  for method in ['mist_mixture','zeroprior','shuffled','nb','apeglm','ashr','deseq2','edger']:
   x=h['lfc_'+method];y=h.truth_logFC
   rows.append(dict(split=split,subset=subset,method=method,n=len(h),rmse=np.sqrt(np.mean((x-y)**2)),rho=spearmanr(x,y).statistic))
pd.DataFrame(rows).to_csv(out/'seqc_recomputed_split_metrics.csv',index=False)
print(pd.DataFrame(rows).groupby(['subset','method'])[['rmse','rho']].agg(['mean','std']).to_string())
d.to_csv(out/'seqc_saved_gene_estimates.csv.gz',index=False)
