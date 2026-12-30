"""First negative to acute positive or unrecorded. No patient-level pairing assumed."""
from host05_joint import *
from scipy.optimize import milp,LinearConstraint
from scipy.sparse import vstack
age,day,typ,first,peak=np.indices((4,4,4,3,3)).reshape(5,-1)
def build(valve=False):
 M=[];b=[]
 def add(x,n): M.append(x.astype(float));b.append(n)
 for i in range(4):
  for j in range(4):
   add((age==i)&(day==j),D[i,j])
   add((age==i)&(typ==j),G[i,j])
 for stat,idx in zip([first,peak],[2173,2212] if valve else [1980,2047]):
  for axis,u,N in [(age,merge(get(idx,5)),T),(day,get(idx+18,3),D.sum(0)[:3]),(typ,get(idx+11,3),G.sum(0)[:3])]:
   pos=u[:,1 if valve else 5]
   for (i,j),n in np.ndenumerate(np.c_[pos,u[:,0]-pos,N-u[:,0]]):add((axis==i)&(stat==j),n)
 return csr_matrix(M),np.array(b)
def run():
 rows=[];proofs={}
 for outcome in ['coronary','valve']:
  A,b=build(outcome=='valve')
  def opt(c,extra=[]):
   r=milp(c.astype(float),integrality=1,constraints=[LinearConstraint(A,b,b)]+extra,options={'threads':1,'mip_rel_gap':0})
   if r.status==2:return None
   assert r.success
   x=np.rint(r.x).astype(int)
   assert np.array_equal(A@x,b)
   return x
  discord=(first==0)&(peak==1)
  lost=(first==0)&(peak!=0)
  den=[int(((first==1)&(age==i))@opt(discord)) for i in [0,1]]
  print(outcome,den)
  for event in ['observed','unknown_as_adverse']:
   y=(first==1)&(age==0)&(peak==0)
   o=(first==1)&(age==1)&((peak==0)|((peak==2)&(event!='observed')))
   diff=y.astype(float)*den[1]-o.astype(float)*den[0]
   for kind,err in [('negative',discord),('negative_or_missing',lost)]:
    need=opt(err,[LinearConstraint(diff,-np.inf,0)])
    if need is not None:proofs[outcome+'_'+event+'_'+kind]=need
    threshold=err@need if need is not None else np.nan
    print(event,kind,'threshold',threshold)
    for cap in [0,25,50,100,200,400,10000]:
     limit=[LinearConstraint(err.astype(float),0,cap)]
     x=opt(y,limit)
     if x is None:continue
     z=opt(-o.astype(float),limit)
     w=opt(diff,limit)
     rows.append([outcome,event,kind,cap,*den,y@x,o@z,(y@x)*den[1]/((o@z)*den[0]),diff@w/np.prod(den),threshold])
 df=pd.DataFrame(rows,columns='outcome event error cap den0 den1 min0 max1 floor_RR min_RD reversal_count'.split())
 df.to_csv(out/'transitions.csv',index=False)
 np.savez_compressed(out/'reversals.npz',**proofs)
 print(df.query("error=='negative' and cap in [0,10000]").round(4).to_string(index=False))
if __name__=='__main__':run()
