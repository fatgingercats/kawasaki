import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
modules=dict(B='MS4A1 CD79A CD79B CD19 CD22',plasma='MZB1 JCHAIN XBP1 SDC1 TNFRSF17',T='CD3D CD3E CD2 TRAC CD247',myeloid='LYZ CD14 CSF1R AIF1 TYROBP',neutrophil='S100A8 S100A9 FCGR3B CEACAM8 CSF3R',endothelium='VWF CDH5 PECAM1 KDR EMCN',muscle='MYH11 ACTA2 TAGLN CNN1 SMTN',matrix='COL1A1 COL3A1 COL1A2 DCN LUM',platelet='PF4 PPBP GP9 ITGA2B GP1BA')
def scores(x):
 d={}
 for k,v in modules.items():
  ids=[g for g in v.split() if g in x and x[g].std()>0]
  print(k,ids)
  if len(ids)>=3:d[k]=x[ids].rank(pct=True).mean(axis=1)
 return pd.DataFrame(d)
def save(rows,name):
 d=pd.DataFrame(rows,columns='endpoint feature effect p'.split())
 d['q']=multipletests(d.p,method='fdr_bh')[1]
 d.to_csv('outputs/host03/'+name+'.csv',index=False)
 print(d.sort_values('p').head(12))
