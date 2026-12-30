from pathlib import Path
import gzip,csv,re
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as sm
out=Path('outputs/host01')
raw=Path('data/raw/m3_omics')
genes='FCGR2A ITPKC BLK CD40 CASP3 FAM167A'.split()
meta={}
for l in gzip.open(raw/'geo/GSE64486_family.soft.gz','rt'):
 if l.startswith('!Sample_title'): title=l.strip().split(' = ')[1]
 if l.startswith('!Sample_supplementary_file_1'):
  k,g=re.search(r'_(\d+X\d+)_(case|control)_',l).groups()
  assert (g=='case')==title.startswith('KD')
  meta['X'+k]=title
t=pd.read_csv(raw/'geo/GSE64486_GSE64486_expression_broad.txt.gz',sep='\t')
x=t.groupby('Gene.Symbol')[list(meta)].mean().T
x['kd']=[int(meta[k].startswith('KD')) for k in x.index]
assert len(x)==15 and x.kd.sum()==8
x['immune']=x.PTPRC
rows=[]
for gene in genes:
 if gene not in x:continue
 a=x[gene][x.kd==1];b=x[gene][x.kd==0]
 u,p=mannwhitneyu(a,b,method='exact' if len(set(x[gene]))==15 else 'asymptotic')
 fit=sm.ols(gene+' ~ kd + immune',x).fit(cov_type='HC3')
 rows.append([gene,a.median(),b.median(),u/56,p,fit.params.kd,fit.pvalues.kd])
def save(name,rows,cols):
 d=pd.DataFrame(rows,columns=cols.split())
 for k in ['p','adj_p']:
  d[k+'_q']=multipletests(d[k],method='fdr_bh')[1]
 d.to_csv(out/(name+'.csv'),index=False)
 print(d.round(4).to_string(index=False))
save('artery',rows,'gene kd control auc p adjusted adj_p')
f=raw/'geo/GSE68004_series_matrix.txt.gz'
info={}
for i,l in enumerate(gzip.open(f,'rt')):
 if l.startswith('!series_matrix_table_begin'):break
 r=next(csv.reader([l],delimiter='\t'))
 if not r:continue
 if r[0]=='!Sample_geo_accession':ids=r[1:]
 if r[0]=='!Sample_characteristics_ch1':info[r[1].split(': ')[0]]=[v.split(': ')[-1] for v in r[1:]]
m=pd.DataFrame(info,index=ids)
m['age']=np.log2(pd.to_numeric(m['age (mos.)']))
m['kd']=m['final condition'].isin(['cKD','inKD']).astype(int)
m=m[m['final condition']!='healthy'].copy()
assert len(m)==125
ann=raw/'platforms/GPL10558.annot.gz'
j=next(j for j,l in enumerate(gzip.open(ann,'rt')) if l.startswith('ID\t'))
a=pd.read_csv(ann,sep='\t',skiprows=j,usecols=['ID','Gene symbol']).set_index('ID')
v=pd.read_csv(f,sep='\t',skiprows=i+1,index_col=0,comment='!').join(a)
v=v[v['Gene symbol'].isin(genes)].groupby('Gene symbol').median().T
m=m.join(v)
rows=[]
for g in v.columns:
 fit=sm.ols(g+' ~ kd*age+C(gender)',m).fit(cov_type='HC3')
 sub=sm.ols(g+' ~ age+C(gender)',m[m.kd==1]).fit(cov_type='HC3')
 rows.append([g,sub.params.age,sub.pvalues.age,fit.params['kd:age'],fit.pvalues['kd:age']])
save('age',rows,'gene KD_slope p interaction adj_p')
x['batch']=x.index.str.split('X').str[1]
x['title']=x.index.map(meta)
print(x[['title','ITPKC','PTPRC']])
rows=[]
for g in genes:
 for formula in ['kd+C(batch)','kd+immune+C(batch)']:
  model=sm.ols(g+' ~ '+formula,x).fit()
  loo=[sm.ols(g+' ~ '+formula,x.drop(i)).fit().params.kd for i in x.index]
  rows.append([g,formula,model.params.kd,model.pvalues.kd,min(loo),max(loo)])
df=pd.DataFrame(rows,columns='gene formula beta p min max'.split())
df.to_csv(out/'batch.csv',index=False)
print(df.head(4))
