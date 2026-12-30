from host05_transition import *
from scipy.optimize import linprog
def run_groups():
 rows=[]
 for outcome in ['coronary','valve']:
  A,b=build(outcome=='valve')
  for name,m in [('all',age>=0),('early',day<2),('no_B',typ!=1),('early_no_B',(day<2)&(typ!=1)),('typical',typ==0),('early_typical',(day<2)&(typ==0))]:
   for cap in [0,25,50,100,200,400,10000]:
    bounds=[]
    for i in [0,1]:
     den=((age==i)&m&(first==1)).astype(float)
     num=den*((peak==0)|((peak==2)&(i==1)))
     r=0
     for _ in range(20):
      res=linprog((num-r*den)*(1-2*i),A_ub=[((first==0)&(peak==1)).astype(float)],b_ub=[cap],A_eq=A,b_eq=b,options={'threads':1})
      assert res.success and den@res.x>0
      v=(num@res.x)/(den@res.x)
      if abs(v-r)<1e-10:break
      r=v
     else:raise ValueError()
     bounds.append(v)
    rows.append([outcome,name,cap,*bounds,bounds[0]/bounds[1]])
 d=pd.DataFrame(rows,columns='outcome subset cap lower0 upper1 floor'.split())
 d.to_csv(out/'strata.csv',index=False)
 print(d.query("outcome=='coronary'").pivot(index='subset',columns='cap',values='floor').round(3))
if __name__=='__main__':run_groups()
