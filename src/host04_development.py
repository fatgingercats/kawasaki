from host04_lib import *
import statsmodels.api as sm
from host03_modules import modules
d=matrix(68004);m=matrix(63881)
def score(x,start):
 e=x.iloc[:,list(x.columns).index(start)+1:].apply(pd.to_numeric)
 e=(e-e.mean())/e.std()
 b=e[genes].copy()
 for k,gl in modules.items():b[k]=e[e.columns.intersection(gl.split())].mean(axis=1)
 for l in open(raw/'reactome/ReactomePathways.gmt'):
  name,id,*gl=l.strip().split('\t')
  if id in ['R-HSA-9942503','R-HSA-202430','R-HSA-210991','R-HSA-983695','R-HSA-196757']:
   b[id]=e[e.columns.intersection(gl)].mean(axis=1)
 return b
x=score(d,'tissue')
z=score(m,'tissue')
target=list(z)
z.index=m.patient_id.str.replace('[AC]$','',regex=True)
z['age']=np.log2(m.age_month.astype(float).values)
z['sex']=m.Sex.astype(float).values
z['cal']=(m.aneurysm!='Normal').astype(int).values
z['day']=m.doi.astype(float).values
z['phase']=m.phase.values
x['age']=np.log2(d['age (mos.)'].astype(float))
x['sex']=d.gender.eq('M').astype(int)
x['kd']=d['final condition'].isin(['cKD','inKD']).astype(int)
acute=z[z.phase=='Acute'].copy();recovery=z[z.phase=='Convalescent']
delta=acute.copy();delta[target]=acute[target]-recovery[target]
sets={'acute':acute,'recovery':recovery,'delta':delta,'KD2':x[x.kd==1],'other':x[x.kd==0],'healthy':x[d['final condition']=='healthy'],'infect':x[(x.kd==0)&(d['final condition']!='healthy')]}
rows=[]
for name,b in sets.items():
 X=b[['age','sex']+(['day'] if name in ['acute','delta'] else [])].copy()
 if name in ['acute','delta']:
  X['cal']=b.cal
  X['axcal']=b.cal*(b.age-b.age.mean())
 for g in target:
  fit=sm.OLS(b[g],sm.add_constant(X),missing='drop').fit(cov_type='HC3')
  for term in ['age','axcal']:
   if term in fit.params:rows.append([name,g,term,fit.nobs,fit.params[term],fit.pvalues[term]])
r=pd.DataFrame(rows,columns='group marker term n beta p'.split())
r['q']=multipletests(r.p,method='fdr_bh')[1]
r.to_csv(out/'development.csv',index=False)
print(r[(r.term=='axcal')].nsmallest(5,'p'))
print(r[r.term=='age'].pivot(index='marker',columns='group',values='beta').round(3))
print(r[r.q<.05].groupby('group').size())
