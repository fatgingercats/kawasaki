"""Partial identification using two outcome tables sharing age, day and diagnostic class."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
import re
out=Path('outputs/host05')
lines=Path('data/processed/m2_pdf_full/2023_24.txt').read_text().split('\n')
def get(i,n):
 def parse(l):
  s=re.sub(r'\([^)]*\)','',l.replace(',',''))
  for k in ['歳','病⽇','か⽉']:s=s.split(k)[-1]
  return list(map(int,re.findall('[0-9]+',s)))
 return np.array([parse(l) for l in lines[i-1:i+n-1]])
def merge(a):
 return np.array([a[0],a[1]+a[2],a[3],a[4]])
T=merge(get(209,5)[:,0])
g=get(1003,8)
g=np.array([g[:2].sum(0),g[2:6].sum(0),*g[6:]])
G=np.c_[g[:,1:3],g[:,3:].sum(1),T-g[:,0]]
v=get(1030,11)[:,1:]
D=np.array([v[:4].sum(0),v[4:7].sum(0),v[7:].sum(0),T-v.sum(0)]).T
assert T.sum()==29841 and G.sum()==D.sum()==T.sum()
# Each age-day-type cell has two marginal histograms, with the same total.
a,d,t,s=np.indices((4,4,4,9)).reshape(4,-1)
def system(i,j,k,l):
 M=[];b=[]
 def add(x,y):M.append(x.astype(float));b.append(y)
 for h in range(4):
  for r in range(4):
   add((a==h)&(d==r)&(s<6),D[h,r])
   add((a==h)&(t==r)&(s<6),G[h,r])
   for z in range(4):add(((a==h)&(d==r)&(t==z))*np.where(s<6,1,-1),0)
 for axis,c,w,N in [(a,merge(get(i,5)),merge(get(l,5)),T),(d,get(j,3),get(l+18,3),D.sum(0)[:3]),(t,get(k,3),get(l+11,3),G.sum(0)[:3])]:
  assert (c[:,1:5].sum(1)==c[:,5]).all()
  tab=np.c_[c[:,1:5],c[:,0]-c[:,5],N-c[:,0],w[:,1],w[:,0]-w[:,1],N-w[:,0]]
  for (h,r),val in np.ndenumerate(tab):add((axis==h)&(s==r),val)
 return csr_matrix(M),np.array(b)
def solve(cost,A,b,integer=False):
 r=linprog(cost,A_eq=A,b_eq=b,integrality=1 if integer else None,method='highs',options={'threads':1,'mip_rel_gap':0})
 if r.status==2:return None
 assert r.success and max(abs(A@r.x-b))<1e-5
 return r.x
def explore():
 from scipy.sparse import vstack
 rows=[];witness=[]
 for phase,args in [('presentation',(1980,1998,1991,2173)),('acute',(2047,2065,2058,2212)),('month',(2109,2127,2120,2252))]:
  A,b=system(*args)
  for subset,m in [('all',a>=0),('no_B',t!=1),('early',d<2),('early_no_B',(d<2)&(t!=1)),('typical',t==0),('early_typical',(d<2)&(t==0))]:
   for label,case in [('any',s<4),('small',s==0),('medium_plus',(s==1)|(s==2))]:
    ref=case|(s==5)|((s==3)&(label!='any'))
    H=np.array([m&(a==0)&case,m&(a==1)&(s==6),m&(a==0)&(s>=6)&(s!=7),m&(a==1)&ref],float)
    vals=np.array([u@solve(sign*u,A,b) for sign,u in zip([1,1,-1,-1],H)])
    vals=np.round(vals,7)
    floor=vals[0]*vals[1]/(vals[2]*vals[3])
    x=solve(np.zeros(len(a)),vstack([A,H]),np.r_[b,vals],True)
    if x is not None:
     assert max(abs(np.rint(x)-x))<1e-5
     for idx in np.flatnonzero(x>.5):
      witness.append([phase,subset,label,a[idx],d[idx],t[idx],s[idx],round(x[idx])])
    rows.append([phase,subset,label,*vals,floor,x is not None])
 df=pd.DataFrame(rows,columns='phase subset endpoint min_C0 min_V1 max_V0 max_C1 floor attained'.split())
 df.to_csv(out/'limits.csv',index=False)
 pd.DataFrame(witness,columns='phase subset endpoint age day diagnosis status n'.split()).to_csv(out/'witness.csv',index=False)
 print(df.query("phase=='acute'").round(3).to_string(index=False))
 print('simultaneous',df.attained.sum(),len(df))
if __name__=='__main__':explore()
