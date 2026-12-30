from host05_joint import *
from scipy.sparse import block_diag,vstack,hstack,eye,kron,csr_matrix
from scipy.optimize import milp,LinearConstraint
phases=['presentation','acute','month']
blocks=[system(*args) for args in [(1980,1998,1991,2173),(2047,2065,2058,2212),(2109,2127,2120,2252)]]
Q=kron(eye(64),csr_matrix([[1]*6+[0]*3]))
A=vstack([block_diag([x for x,y in blocks]),kron([[1,-1,0],[0,1,-1]],Q)]).tocsr()
b=np.r_[np.concatenate([y for x,y in blocks]),np.zeros(128)]
def objective(phase,subset,label):
 m={'all':a>=0,'no_B':t!=1,'early':d<2,'early_no_B':(d<2)&(t!=1),'typical':t==0,'early_typical':(d<2)&(t==0)}[subset]
 case={'any':s<4,'small':s==0,'medium_plus':(s==1)|(s==2)}[label]
 ref=case|(s==5)|((s==3)&(label!='any'))
 H=np.array([m&(a==0)&case,m&(a==1)&(s==6),m&(a==0)&(s>=6)&(s!=7),m&(a==1)&ref],float)
 return np.kron(np.eye(3)[phases.index(phase)],H)
def ratio(v):return v[0]*v[1]/(v[2]*v[3])
def sharp(H,vals):
 # Cover all integer count vectors that could beat current best by branching on
 # one coordinate whose optimistic value was infeasible jointly with the others.
 S=np.array([1,1,-1,-1])
 def opt(w,lo,hi):
  r=milp(w@H,integrality=1,constraints=[LinearConstraint(A,b,b),LinearConstraint(H,lo,hi)],options={'threads':1,'mip_rel_gap':0})
  if r.status==2:return None
  assert r.success
  x=np.rint(r.x);assert max(abs(A@x-b))==0
  return x
 lo=np.maximum(0,vals*(S>0));hi=np.where(S<0,vals,T.sum())
 best=opt(S/np.maximum(1,vals),lo,hi)
 bestval=ratio(H@best)
 queue=[(lo,hi)]
 nodes=0
 while queue:
  l,u=queue.pop();nodes+=1
  if u[2]*u[3]==0 or ratio(np.where(S>0,l,u))>=bestval-1e-12:continue
  l=l.copy();u=u.copy()
  for i in range(4):
   x=opt(np.eye(4)[i]*S[i],l,u)
   if x is None:break
   v=H@x
   if S[i]>0:l[i]=v[i]
   else:u[i]=v[i]
   if v[2]*v[3] and ratio(v)<bestval:bestval=ratio(v);best=x
   if ratio(np.where(S>0,l,u))>=bestval-1e-12:break
  else:
   z=np.where(S>0,l,u)
   x=opt(S,z,z)
   if x is not None:best=x;bestval=ratio(z);continue
   i=np.argmax(np.where(l<u,abs(v-z)/np.maximum(z,1),-1))
   assert u[i]>l[i]
   mid=int((l[i]+u[i])/2)
   l2=l.copy();u2=u.copy();l2[i]=mid+1;u2[i]=mid
   queue.extend([(l2,u),(l,u2)])
 return best,nodes
if __name__=='__main__':
 rows=[];proofs=[]
 for row in pd.read_csv(out/'limits.csv').itertuples():
  key=[row.phase,row.subset,row.endpoint]
  H=objective(*key)
  vals=np.array(row[4:8])
  x=solve(np.zeros(A.shape[1]),vstack([A,H]),np.r_[b,vals],True)
  nodes=0
  if x is None:x,nodes=sharp(H,vals)
  x=np.rint(x);v=H@x
  assert np.array_equal(A@x,b) and ratio(v)>=row.floor-1e-10
  rows.append(key+list(v)+[ratio(v),nodes])
  proofs.append(x.astype(np.int32))
  if nodes:print(rows[-1],flush=True)
 pd.DataFrame(rows,columns='phase subset endpoint C0 V1 V0 C1 sharp nodes'.split()).to_csv(out/'shared.csv',index=False)
 np.savez_compressed(out/'proofs.npz',tables=np.array(proofs))
