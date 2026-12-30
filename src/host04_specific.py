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
from host04_lib import *
from host03_modules import modules
x=x.T
exclude=set(' '.join(modules.values()).split())|{g for g in x if g.startswith(('IGH','IGK','IGL','HLA-','TRAV','TRBV','TRBC','TRAC','CD3'))}
z=x.drop(columns=list(exclude),errors='ignore')
y=np.r_[np.ones(8),np.zeros(7)]
run(paths(z),y,np.ones((15,1)),'depleted',True)
cov=np.column_stack((np.ones(15),x.PTPRC))
run(paths(z),y,cov,'residual',perm=3000)
