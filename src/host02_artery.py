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
x=x[x.std(axis=1)>0].dropna()
a=x.values[:,:8];b=x.values[:,8:]
pr=mannwhitneyu(a,b,axis=1,method='asymptotic').pvalue
pt=ttest_ind(a,b,axis=1,equal_var=False).pvalue
for name,v in [('rank',pr),('welch',pt)]:
 i=x.index.get_loc('ITPKC')
 print(name,len(v),v[i],multipletests(v,method='fdr_bh')[1][i],(v<=v[i]).sum())
y=x.loc['ITPKC'].values
sets=[np.arange(15)[x.columns.str.startswith(prefix)] for prefix in ['X8502','X8898']]
assert [len(g) for g in sets]==[4,7]
def diff(g,s):return y[list(s)].mean()-y[np.setdiff1d(g,s)].mean()
obs=np.mean([diff(g,g[g<8]) for g in sets])
null=np.array([(diff(sets[0],i)+diff(sets[1],j))/2 for i in combinations(sets[0],2) for j in combinations(sets[1],2)])
print('prefix exact',obs,len(null),np.mean(abs(null)>=abs(obs)-1e-10))
for group in [y[:4],y[4:8]]:print('subgroup',np.median(group),mannwhitneyu(group,y[8:],method='exact'))
