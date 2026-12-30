from host06_regions import *
from itertools import combinations,product
R=[list(range(2,8)),list(range(31,36)),list(range(40,47))]
selected=[[2,3,5,7],[32],[46]]
null=list(product(*[list(combinations(r,len(sel))) for r,sel in zip(R,selected)]))
def contrast(u,g,sel):
 return u[list(sel)].mean()-u[[i for i in g if i not in sel]].mean()
rows=[]
for l,h in [(2003,2024),(2003,2010),(2011,2019),(2020,2022),(2023,2024)]:
 u=np.log(p.loc[l:h]).mean()
 z=np.array([contrast(u,r,s) for r,s in zip(R,selected)])
 v=np.array([[contrast(u,r,s) for r,s in zip(R,lab)] for lab in null])
 for weights in [[4,1,1],[1,1,1]]:
  est=np.average(z,weights=weights)
  sim=np.average(v,axis=1,weights=weights)
  rows.append([l,h,str(weights),*np.exp(z),np.exp(est),len(v),np.mean(abs(sim)>=abs(est)-1e-9)])
w=pd.DataFrame(rows,columns='start end weights Tohoku Chugoku Kyushu ratio assignments descriptive_p'.split())
w.to_csv(out/'within.csv',index=False);print(w.round(4).to_string(index=False))
