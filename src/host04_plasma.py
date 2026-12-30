from host04_lib import *
from host03_modules import modules
import statsmodels.api as st
m=matrix(63881)
def titles(i):
 for r in csv.reader(gzip.open(raw/f'geo/GSE{i}_series_matrix.txt.gz','rt'),delimiter='\t'):
  if r and r[0]=='!Sample_title':return r[1:]
m.index=titles(63881)
b=matrix(73463);b.index=titles(73463)
p=modules['plasma'].split()
alt='DERL3 FKBP11 SEC11C PRDM1 IRF4 CD38'.split()
outrows=[]
for name,dat in [('all',m),('matched',m.loc[b.index]),('other_processing',b)]:
 a=m.loc[dat.index];a=a[a.phase=='Acute'].copy()
 a['age']=np.log2(a.age_month.astype(float));a.age-=a.age.mean()
 a['sex']=a.Sex.astype(float);a['day']=a.doi.astype(float)
 a['cal']=(a.aneurysm!='Normal').astype(int)
 a['axcal']=a.age*a.cal
 a['quad']=a.age**2
 a['axday']=a.age*a.day
 a['idnum']=a.index.str.extract(r'(\d+)',expand=False).astype(float)
 z=dat[p+alt+modules['B'].split()+modules['T'].replace('TRAC','').split()+modules['neutrophil'].split()].astype(float)
 z=(z-z.mean())/z.std()
 for k in ['B','T','neutrophil']:a[k]=z[z.columns.intersection(modules[k].split())].mean(axis=1)
 features={'panel':p,'alternative':alt,'secretory':['JCHAIN','MZB1','TNFRSF17','FKBP11','DERL3']}
 features.update({g:[g] for g in p+alt})
 features.update({'omit_'+g:[v for v in p if v!=g] for g in p})
 for key,ids in features.items():
  a['v']=z[ids].mean(axis=1)
  basic=['age','sex','day','cal','axcal']
  checks={'base':(a,[])}
  if key in ['panel','alternative','secretory']:
   checks.update({'composition':(a,['B','T','neutrophil']),'quadratic':(a,['quad','axday']),'noOFI':(a[a.phenotype!='OFI'],[]),'under5':(a[a.age_month.astype(float)<60],[]),'noninfant':(a[a.age_month.astype(float)>=12],[]),'CAA':(a[a.aneurysm!='Dilated'],[]),'early':(a[a.day<=7],[]),'id':(a,['idnum'])})
  for label,(t,extra) in checks.items():
   f=st.OLS(t.v,st.add_constant(t[basic+extra])).fit(cov_type='HC3')
   outrows.append([name,key,label,len(t),f.params.axcal,f.pvalues.axcal])
  if name=='all' and key=='panel':
   print(a.groupby([pd.cut(a.age_month.astype(float),[-1,11.999,35.999,59.999,500]),'cal'],observed=True).v.agg(['size','mean','median']))
   a[['v','age','sex','day','cal','axcal']].reset_index(drop=True).to_csv(out/'plasma_input.csv',index=False)
r=pd.DataFrame(outrows,columns='data feature check n beta p'.split())
r['q']=multipletests(r.p,method='fdr_bh')[1]
r.to_csv(out/'plasma.csv',index=False)
print(r[(r.data=='all')&((r.feature=='panel')|(r.check=='base'))].round(5))
