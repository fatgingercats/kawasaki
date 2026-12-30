from itertools import product
import numpy as np,pandas as pd
from scipy.optimize import linprog
from pathlib import Path
out=Path('outputs/host04')
# Onouchi Circ J 2012 Table 3. Entries for HLA BLK CD40 in TW use CHB proxies
f=pd.DataFrame([[.79,.37,.75,.71,.16,.67],[.63,.31,.73,.81,.054,.68],[.54,.73,.58,.88,.15,.87]],index=['JPN','TW_CHB','EUR'],columns='FCGR2A CASP3 HLA BLK ITPKC CD40'.split())
f.to_csv(out/'raf.csv')
a=np.array(list(product(range(3),repeat=6)))
def bound(p,rr,sign):
 costs=np.exp(a@np.log(rr))
 lp=linprog(sign*costs,A_eq=np.vstack([np.ones(len(a)),a.T]),b_eq=np.r_[1,2*p],bounds=(0,None),method='highs',options={'threads':1})
 assert lp.success
 return sign*lp.fun
res=[]
for u,v in [('JPN','EUR'),('JPN','TW_CHB'),('TW_CHB','EUR')]:
 p=f.loc[u].values;q=f.loc[v].values
 for other in [1,1.1,1.2,1.3,1.5,2]:
  rr=np.array([1.32,other,other,other,1.52,other])
  ratio=np.prod(((1+p*(rr-1))/(1+q*(rr-1)))**2)
  mx=np.prod(np.maximum(p/q,1)**2)
  res.append([u,v,other,ratio,bound(p,rr,-1)/bound(q,rr,1),mx])
r=pd.DataFrame(res,columns='num den other_OR model arbitrary_correlation_max independent_unbounded_OR_ceiling'.split())
print(r.round(4).to_string(index=False))
r.to_csv(out/'ancestry.csv',index=False)
