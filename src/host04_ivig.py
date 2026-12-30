from host04_lib import *
a=matrix(63881)
a=a.loc[a.phase=='Acute']
d=pd.read_csv(out/'plasma_input.csv')
assert np.allclose(a.doi.astype(float),d.day) and np.array_equal(d.cal,a.aneurysm!='Normal')
d['resistant']=(a.ivig=='Resistant').astype(float).values
print(pd.crosstab(d.resistant,d.cal))
rows=[]
for key,sub,extra in [('pooled',d,'+resistant*age'),('responsive',d[d.resistant==0],''),('resistant',d[d.resistant==1],''),('nonlinear',d,'+resistant*age+I(day**2)+I(age**2)+age:day+cal:day'),('threeway',d,'+resistant*age*cal')]:
 fit=sm.ols('v~age*cal+day+sex'+extra,sub).fit(cov_type='HC3')
 for term in ['age:cal','resistant:age','resistant:age:cal']:
  if term in fit.params:rows.append([key,len(sub),term,fit.params[term],fit.bse[term],fit.pvalues[term]])
r=pd.DataFrame(rows,columns='subset n term beta se p'.split())
r['q']=multipletests(r.p,method='fdr_bh')[1]
r.to_csv(out/'ivig.csv',index=False);print(r)
