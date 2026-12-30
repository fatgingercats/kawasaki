from pathlib import Path
import gzip,csv,re
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as sm
out=Path('outputs/host01')
def save(name,d):
 d.to_csv(out/(name+'.csv'),index=False)
 print(d.round(4).to_string(index=False))
# GWAS lookup
genes=dict(zip('rs1801274 rs28493229 rs2254546 rs4813003 rs2857151 rs2233152'.split(),'FCGR2A ITPKC BLK CD40 HLA MIA'.split()))
rows=[]
for id in ['13537','14243']:
 with gzip.open('data/raw/m2_gwas/files/GCST900'+id+'.h.tsv.gz','rt') as f:
  cols=next(f).strip().split('\t')
  for l in f:
   rs=l.split('\t',2)[1]
   if rs in genes:
    d=dict(zip(cols,l.strip().split('\t')))
    rows.append([id,genes[rs],rs,d['hm_effect_allele'],d['hm_odds_ratio'],d['p_value']])
save('lookup',pd.DataFrame(rows,columns='study locus rs effect OR p'.split()))
