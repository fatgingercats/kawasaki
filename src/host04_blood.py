from host04_lib import *
m=matrix(63881)
expr=m.iloc[:,list(m.columns).index('tissue')+1:].apply(pd.to_numeric)
expr.index=m.patient_id.str.replace('[AC]$','',regex=True)
m.index=expr.index
mask=m.phase=='Acute'
a=m[mask]
cov=np.column_stack([np.ones(len(a)),np.log1p(a.age_month.astype(float)),a.Sex.astype(float),a.doi.astype(float)])
y=(a.aneurysm!='Normal').values.astype(float)
e=expr[mask.values].dropna(axis=1);e=e.loc[:,e.std()>0]
run(e,y,cov,'acute_genes',perm=0)
v=paths(expr)
run(v[mask.values],y,cov,'acute_paths',perm=1000)
ix=a.index.isin(m[~mask].index)
delta=v[mask.values].loc[a.index[ix]]-v[~mask.values].loc[a.index[ix]]
run(delta,y[ix],cov[ix],'paired_paths',perm=1000)
