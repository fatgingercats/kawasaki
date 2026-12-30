from host04_lib import *
from host03_modules import modules
m=matrix(63881)
e=m.iloc[:,list(m.columns).index('tissue')+1:].apply(pd.to_numeric)
z=((e-e.mean())/e.std()).dropna(axis=1)
a=m[m.phase=='Acute']
age=np.log2(a.age_month.astype(float));age-=age.mean()
day=a.doi.astype(float)
cal=(a.aneurysm!='Normal').astype(float)
C=np.c_[np.ones(len(a)),age,a.Sex.astype(float),day,cal]
target=age.values*cal.values
p=paths(z)
run(p.loc[a.index],target,C,'interaction_paths',perm=1000)
run(z.loc[a.index],target,C,'interaction_genes',perm=0)
rng=np.random.default_rng(1500)
Z=z.loc[a.index].values
cols=z.columns.get_indexer(modules['plasma'].split())
q=np.linalg.qr(C)[0]
r=target-q@(q.T@target);r/=np.linalg.norm(r)
def metric(x):
 x=x-q@(q.T@x)
 return abs(r@x)/np.linalg.norm(x,axis=0)
v=metric(Z[:,cols].mean(axis=1,keepdims=True))[0]
coher=np.corrcoef(Z[:,cols].T)[np.triu_indices(5,1)].mean()
print('plasma',v,'coherence',coher)
from collections import Counter
hits=Counter()
for _ in range(100):
 i=rng.integers(Z.shape[1],size=(1000,5))
 s=Z[:,i]
 score=metric(s.mean(2))
 hits['naive']+=sum(score>=v)
print(hits)
