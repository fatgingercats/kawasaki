from host04_lib import matrix
import pandas as pd
genes='HSPD1 HSPE1 IL1B TNF CXCL10 IFIT1 S100A8 S100A9'.split()
rows=[]
for i,k,c in [(73461,'category','Control'),(68004,'final condition','healthy'),(63881,'phase','Convalescent')]:
 d=matrix(i)
 for name,g in d.groupby(k):
  if name==c:continue
  x=g[genes];y=d.loc[d[k]==c,genes]
  if i==63881:
   x=x.set_axis(g.patient_id.str[:-1]);y=y.set_axis(d.loc[d[k]==c,'patient_id'].str[:-1])
   assert x.index.is_unique and y.index.is_unique
   x,y=x.align(y,join='inner')
  rows.append(dict(GSE=i,group=name,ref=c,n=len(x),nref=len(y),**((x.mean()-y.mean())/y.std())))
r=pd.DataFrame(rows).round(2)
print(r.to_string(index=False))
r.to_csv('outputs/host19/contrasts.csv',index=False)
