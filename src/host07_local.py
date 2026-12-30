from host07_panel import *
from itertools import product
# Fix region counts, remove each region's own mean log incidence.
G=group_map()
def weights(mie):
 regions=[list(range(2,8)),list(range(31,36)),list(range(40,47)),list(range(24 if mie else 25,31)),list(range(36,40))]
 hi=G['jas_high'];lo=G['jas_low'] if mie else G['jas_low'][1:]
 parts=[]
 for j,r in enumerate(regions):
  group=hi if j<3 else lo
  sel=[i for i in r if i in group]
  opts=[tuple(sel)]+[t for t in combinations(r,len(sel)) if t!=tuple(sel)]
  a=np.zeros((len(opts),47))
  for k,t in enumerate(opts):
   for i in r:a[k,i-1]=(float(i in t)-len(sel)/len(r))*(1 if j<3 else -1)/len(group)
  parts.append(a)
 return parts
def null(parts,x):
 v=np.array([0.])
 for mat in parts:v=(v[:,None]+mat@np.log(x)).ravel()
 return v
rows=[]
def test(label,x):
 for mie in [True,False]:
  parts=weights(mie)
  a=null(parts[:3],x);b=null(parts[3:],x)
  sim=(a[:,None]+b).ravel()
  rows.append([label,mie,np.exp(a[0]),np.exp(-b[0]),np.exp(sim[0]),len(sim),np.mean(abs(sim)>=abs(sim[0])-1e-10)])
for l,h in [(2003,2024),(2003,2010),(2011,2018),(2019,2020),(2021,2022),(2023,2024)]:
 test(f'{l}-{h}',np.exp(np.log(p.loc[:,l:h]).mean(axis=1)).values)
for t,Q in panel().groupby('start'):
 q=Q.set_index('code').sort_index()
 test(f'{t}_inv_response',(q.rate/q.coverage).values)
r=pd.DataFrame(rows,columns='period include_Mie hi_relative low_relative ratio n_reassignments p'.split())
r.to_csv(out/'local.csv',index=False);print(r.round(4).to_string(index=False))
