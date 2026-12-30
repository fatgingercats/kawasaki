from host05_transition import *
def run():
 A,b=build()
 c=((first==0)&(peak==1)).astype(float)
 rows=[];proofs={}
 for name,m in [('early',day<2),('no_B',typ!=1),('early_no_B',(day<2)&(typ!=1)),('typical',typ==0),('early_typical',(day<2)&(typ==0))]:
  den=np.array([m&(first==1)&(age==i) for i in [0,1]],float)
  for mode in ['observed','worst']:
   num=den*np.array([peak==0,(peak==0)|((peak==2)&(mode=='worst'))])
   best=None
   for rate in np.arange(.005,.081,.001):
    B=(num-rate*den)*np.array([[1],[-1]])
    r=milp(c,integrality=1,constraints=[LinearConstraint(A,b,b),LinearConstraint(B,-np.inf,0)],options={'threads':1,'mip_rel_gap':0})
    if r.status==2:continue
    assert r.success
    x=np.rint(r.x).astype(int)
    assert np.array_equal(A@x,b)
    p=num@x/(den@x)
    assert p[0]<=p[1]+1e-10
    if best is None or c@x<best[0]:best=[c@x,*p,*(num@x),*(den@x)];proofs[name+'_'+mode]=x
    if best[0]==0:break
   if best is not None:rows.append([name,mode,*best])
 df=pd.DataFrame(rows,columns='subset mode feasible_discordance rate0 rate1 n0 n1 den0 den1'.split())
 df.to_csv(out/'counter.csv',index=False);print(df.to_string(index=False))
 np.savez_compressed(out/'counter.npz',**proofs)
if __name__=='__main__':run()
