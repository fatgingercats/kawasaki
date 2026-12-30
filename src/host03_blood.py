import csv,gzip,re
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu,wilcoxon
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as sm
raw=Path('data/raw/m3_omics')
out=Path('outputs/host02')
genes='ITPKC FCGR2A BLK CASP3 CD40 FAM167A'.split()
ann=raw/'platforms/GPL10558.annot.gz'
j=next(i for i,l in enumerate(gzip.open(ann,'rt')) if l.startswith('ID\t'))
a=pd.read_csv(ann,sep='\t',skiprows=j,usecols=['ID','Gene symbol']).set_index('ID')
def matrix(id):
 f=raw/f'geo/GSE{id}_series_matrix.txt.gz'
 info={}
 for i,l in enumerate(gzip.open(f,'rt')):
  if l.startswith('!series_matrix_table_begin'):break
  r=next(csv.reader([l],delimiter='\t'))
  if not r:continue
  if r[0]=='!Sample_geo_accession':ids=r[1:]
  if r[0]=='!Sample_characteristics_ch1':info[r[1].split(': ')[0]]=[v.split(': ',1)[-1] for v in r[1:]]
 m=pd.DataFrame(info,index=ids)
 v=pd.read_csv(f,sep='\t',skiprows=i+1,index_col=0,comment='!').join(a)
 v=v[v['Gene symbol'].isin(genes+' '.join(modules.values()).split())].groupby('Gene symbol').median().T
 return m.join(v)
from host03_modules import modules,scores,save
m=matrix(63881)
s=scores(m)
m=m.join(s)
m.index=m.patient_id.str.replace('[AC]$','',regex=True)
x=m[m.phase=='Acute'].copy()
y=m[m.phase=='Convalescent']
assert x.index.is_unique and y.index.is_unique
x['age']=np.log1p(pd.to_numeric(x.age_month))
x['day']=pd.to_numeric(x.doi)
x['cal']=(x.aneurysm!='Normal').astype(int)
rows=[]
for g in list(s)+genes:
 for label,v in [('acute',x[g]),('recovery',y[g]),('delta',x[g]-y[g])]:
  fit=sm.ols('value ~ cal+age+day+C(Sex)',x.assign(value=v)).fit(cov_type='HC3')
  rows.append([label,g,fit.params.cal,fit.pvalues.cal])
save(rows,'blood')
