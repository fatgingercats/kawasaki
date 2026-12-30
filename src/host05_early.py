from host05_transition import *
# Exact reversal thresholds, using bisection on the shared rate.
A,b=build()
cost=((first==0)&(peak==1)).astype(float)
den=np.array([(day<2)&(first==1)&(age==i) for i in [0,1]],float)
rows=[];proofs={}
for mode in ['observed','worst']:
 num=den*np.array([peak==0,(peak==0)|((peak==2)&(mode=='worst'))])
 best=1e6;queue=[(0,1)];n=0
 while queue:
  l,u=queue.pop();n+=1
  B=num-den*np.array([[u],[l]])
  res=milp(cost,integrality=1,constraints=[LinearConstraint(A,b,b),LinearConstraint(B*np.array([[1],[-1]]),-np.inf,0)],options={'threads':1,'mip_rel_gap':0})
  if res.status==2:continue
  assert res.success
  x=np.rint(res.x).astype(int)
  assert np.array_equal(A@x,b)
  if cost@x>=best:continue
  N=num@x;D0=den@x
  if N[0]*D0[1]<=N[1]*D0[0]:
   best=cost@x;proofs[mode]=x
  else:
   assert u-l>1e-10
   mid=(l+u)/2
   queue.extend([(l,mid),(mid,u)])
 x=proofs[mode];rows.append([mode,best,*(num@x),*(den@x),n])
df=pd.DataFrame(rows,columns='mode threshold n0 n1 den0 den1 nodes'.split())
df.to_csv(out/'early.csv',index=False);print(df)
np.savez_compressed(out/'early.npz',**proofs)
