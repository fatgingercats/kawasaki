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
 v=v[v['Gene symbol'].isin(genes+' MS4A1 CD79A CD79B CD19 CD22'.split())].groupby('Gene symbol').median().T
 return m.join(v)
m=matrix(63881)
print(m.groupby(['phase','phenotype','aneurysm','ivig']).size())
print(m.patient_id.tail(),m.ITPKC.describe())
m['pid']=m.patient_id.str.replace('[AC]$','',regex=True)
print('duplicates',m.duplicated(['pid','phase']).sum())
print(m.groupby('pid')[['age_month','Sex','aneurysm','phenotype']].nunique().max())
print(m.age_month.unique()[-10:])
assert not m.duplicated(['pid','phase']).any()
assert m.groupby('pid')[['age_month','Sex','aneurysm']].nunique().max().max()==1
rows=[]
def compare(label,x,y,paired=False):
 for g in genes:
  a1=x[g].dropna();b1=y[g].dropna()
  if paired:
   ids=a1.index.intersection(b1.index);a1=a1.loc[ids];b1=b1.loc[ids]
   p=wilcoxon(a1,b1).pvalue;auc=(a1>b1).mean()
  else:
   u,p=mannwhitneyu(a1,b1);auc=u/(len(a1)*len(b1))
  rows.append([label,g,len(a1),len(b1),auc,p])
for label,d in [('all',m),('excludeOFI',m[m.phenotype!='OFI'])]:
 x=d[d.phase=='Acute'].set_index('pid')
 y=d[d.phase=='Convalescent'].set_index('pid')
 compare(label+'_paired',x,y,True)
 compare(label+'_CAA',x[x.aneurysm=='Aneurysm'],x[x.aneurysm=='Normal'])
 compare(label+'_IVIG',x[x.ivig=='Resistant'],x[x.ivig=='Responsive'])
 compare(label+'_CAL',x[x.aneurysm!='Normal'],x[x.aneurysm=='Normal'])
for num,key,kd,groups in [(73461,'category',['KD'],['Control','Definite Viral','Definite Bacterial','JIA','HSP']),(68004,'final condition',['cKD','inKD'],['HAdV','GAS','healthy'])]:
 z=matrix(num)
 for c in groups:compare(str(num)+c,z[z[key].isin(kd)],z[z[key].isin([c,'GAS/SF'] if c=='GAS' else [c])])
v=pd.read_csv(raw/'geo/GSE178491_GEOUpload_processedfile.csv.gz',index_col=0).groupby('genename').sum().T
d=pd.read_csv('outputs/audit02/GSE178491.csv',index_col=0)
d=d[d['cdna prep']=='ribosomal/globin depletion']
z=d.join(v[genes].div(v.sum(axis=1),axis=0))
compare('178491_fever',z[z.group=='KD'],z[z.group=='Febrile control'])
r=pd.DataFrame(rows,columns='contrast gene n1 n2 rank_probability p'.split())
r['q']=multipletests(r.p,method='fdr_bh')[1]
r.to_csv(out/'blood.csv',index=False)
print(r[r.gene=='ITPKC'].round(4).to_string(index=False))
print(r[(r.q<.05)&r.contrast.str.contains('CAA|CAL|IVIG')])
markers=['MS4A1','CD79A','CD79B','CD19','CD22']
m['B']=m[markers].rank(pct=True).mean(axis=1)
m['age']=np.log1p(pd.to_numeric(m.age_month))
m['day']=pd.to_numeric(m.doi,errors='coerce')
m['cal']=(m.aneurysm!='Normal').astype(int)
acute=m[m.phase=='Acute'].set_index('pid')
conv=m[m.phase=='Convalescent'].set_index('pid')
res=[]
for phase,sub in [('acute',acute),('recovery',conv),('change',acute.loc[acute.index.intersection(conv.index)].copy()),('restricted',acute[acute.phenotype!='OFI'])]:
 if phase=='change':sub[genes]=sub[genes]-conv.loc[sub.index,genes]
 for g in genes+['B']:
  for adj in [False,True]:
   if adj and g=='B':continue
   fit=sm.ols(g+' ~ cal + age + C(Sex)'+(' + day' if phase!='recovery' else '')+(' + B' if adj else ''),sub).fit(cov_type='HC3')
   res.append([phase,g,adj,fit.nobs,fit.params.cal,fit.pvalues.cal])
df=pd.DataFrame(res,columns='phase gene adjust_B n beta p'.split())
df['q']=multipletests(df.p,method='fdr_bh')[1]
df.to_csv(out/'adjusted.csv',index=False)
print(df[(df.phase=='acute')|(df.q<.05)].round(5))
