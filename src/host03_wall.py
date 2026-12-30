from pathlib import Path
import gzip,re
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu,ttest_ind
from statsmodels.stats.multitest import multipletests
from itertools import combinations
p=Path('data/raw/m3_omics/geo')
meta={}
for l in gzip.open(p/'GSE64486_family.soft.gz','rt'):
 if l.startswith('!Sample_title'):title=l.strip().split(' = ')[1]
 if l.startswith('!Sample_supplementary_file_1'):meta['X'+re.search(r'_(\d+X\d+)_',l)[1]]=title
x=pd.read_csv(p/'GSE64486_GSE64486_expression_broad.txt.gz',sep='\t').groupby('Gene.Symbol')[list(meta)].mean()
assert all(v.startswith('KD') for v in list(meta.values())[:8])
from host03_modules import scores,save
z=scores(x.T)
rows=[]
for g in z:
 v=z[g].values
 u,p=mannwhitneyu(v[:8],v[8:],method='asymptotic')
 rows.append(['wall',g,u/56,p])
save(rows,'wall')
# Normalise ITPKC against vascular marker medians on original transformed scale
from host03_modules import modules
for g in ['muscle','endothelium','matrix','myeloid']:
 v=(x.loc['ITPKC']-x.reindex(modules[g].split()).median()).values
 print(g,np.median(v[:8])-np.median(v[8:]),mannwhitneyu(v[:8],v[8:]))
from host03_modules import modules
rows=[]
for g in ['B','T','plasma','myeloid']:
 ids=x.index.intersection(modules[g].split())
 ranks=x.loc[ids].T.rank(pct=True)
 for drop in ['none']+list(ids):
  v=ranks.drop(columns=drop,errors='ignore').mean(axis=1).values
  rows.append([g,drop,mannwhitneyu(v[:8],v[8:]).statistic/56])
pd.DataFrame(rows,columns=['module','omitted','AUC']).to_csv('outputs/host03/robust.csv',index=False)
for k in ['B','T','plasma']:
 v=z[k]-z.myeloid
 print(k,'relative myeloid',mannwhitneyu(v.iloc[:8],v.iloc[8:]))
