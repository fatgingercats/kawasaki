from host04_national import *
# Four types: typical, atypical, incomplete (both categories), unknown
a8=get(1003,8)
g=np.array([a8[:2].sum(0),a8[2:6].sum(0),*a8[6:]])
G=np.c_[g[:,1:3],g[:,3:].sum(1),T-g[:,0]]
assert (G.sum(1)==T).all() and G[:,3].sum()==5
aa,dd,tt,ss=np.indices((4,4,4,6)).reshape(4,-1)
results=[]
def margins(tab,tot):
 assert (tab[:,1:5].sum(1)==tab[:,5]).all()
 return np.c_[tab[:,1:5],tab[:,0]-tab[:,5],tot-tab[:,0]]
for phase,start,ds,ts in [('presentation',1980,1998,1991),('acute',2047,2065,2058),('month',2109,2127,2120)]:
 M=[];rhs=[]
 u=get(start);byage=margins(np.stack([merge(v) for v in u.T],1),T)
 for x,y,tab in [(aa,tt,G),(aa,dd,days),(aa,ss,byage),(dd,ss,margins(get(ds,3),days.sum(0)[:3])),(tt,ss,margins(get(ts,3),G.sum(0)[:3]))]:
  for (i,j),val in np.ndenumerate(tab):
   M.append(((x==i)&(y==j)).astype(float));rhs.append(val)
 def solve(mask,case,high):
  den=(mask&(aa==int(high))).astype(float)
  num=den*(case|((ss==5)&high))
  r=0
  for _ in range(20):
   sol=linprog((num-den*r)*(-1 if high else 1),A_eq=M,b_eq=rhs,options={'threads':1})
   assert sol.success,sol.message
   assert np.max(abs(M@sol.x-rhs))<1e-6
   v=num@sol.x/(den@sol.x)
   if abs(v-r)<1e-10:return v
   r=v
  raise RuntimeError
 for name,mask in [('all',tt>=0),('typical',tt==0),('both',(dd<2)&(tt!=1)),('early_typical',(dd<2)&(tt==0)),('exclude_atyp',tt!=1)]:
  for endpoint,case in [('any',ss<4),('classified',ss<3),('medium_plus',(ss==1)|(ss==2))]:
   lo=solve(mask,case,False);hi=solve(mask,case,True)
   results.append([phase,name,endpoint,lo,hi,lo/hi])
df=pd.DataFrame(results,columns='phase subset endpoint lower_rate upper_ref lower_RR'.split())
print(df.round(4));df.to_csv(out/'joint.csv',index=False)
