from host04_lib import *
def titles(n):
 for row in csv.reader(gzip.open(raw/f'geo/GSE{n}_series_matrix.txt.gz','rt'),delimiter='\t'):
  if row and row[0]=='!Sample_title':return row[1:]
m=matrix(63881);b=matrix(73463)
m.index=titles(63881);b.index=titles(73463)
assert m.index.is_unique and b.index.is_unique and not len(b.index.difference(m.index))
print(pd.crosstab(m.phase,m.index.isin(b.index)))
print(pd.crosstab(m.phenotype,m.index.isin(b.index)))
common=m.columns.intersection(b.columns)
cols=m[common].select_dtypes('number').columns
x=m.loc[b.index,cols];v=b[cols]
keep=(x.std()>0)&(v.std()>0)
x=x.loc[:,keep];v=v.loc[:,keep]
def standard(z):
 z=(z-z.mean())/z.std()
 return z.div(np.linalg.norm(z,axis=1),axis=0).to_numpy()
C=standard(x)@standard(v).T
print(C.shape,len(x.columns),np.quantile(np.diag(C),[0,.25,.5,1]),np.mean(C.argmax(axis=1)==np.arange(len(C))))
assert np.array_equal(C.argmax(axis=1),np.arange(len(C)))
pd.DataFrame(dict(title=b.index,cosine=np.diag(C),best=C.max(1),runner_up=np.partition(C,-2,axis=1)[:,-2],phase=m.loc[b.index,'phase'].values)).to_csv(out/'overlap.csv',index=False)
a=m[(m.phase=='Acute')&m.index.isin(b.index)].copy()
print(pd.crosstab(a.phenotype,a.aneurysm))
cov=np.column_stack([np.ones(len(a)),np.log1p(a.age_month.astype(float)),a.Sex.astype(float),a.doi.astype(float)])
y=(a.aneurysm!='Normal').values.astype(float)
for name,d in [('original',x),('reprocessed',v)]:
 score=paths(d.loc[a.index])
 run(score,y,cov,'subset_'+name,perm=2000)
