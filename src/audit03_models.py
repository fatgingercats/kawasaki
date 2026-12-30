"""Two-way held-out reconstruction, not prospective forecasting."""
from pathlib import Path
import pandas as pd,numpy as np
out=Path('outputs/audit03')
a=pd.read_csv(out/'annual.csv').pivot(index='year',columns='age',values='incidence_total')
r=[]
for start in [2013,2015,2017,2019]:
    y=np.log(a.loc[2023:].values/a.loc[start:2019].mean().values)
    for name,x in [('common',[0]*5),('infant',[0,1,1,1,1]),('linear',range(5)),('age2',[0,0,1,1,1]),('age3',[0,0,0,1,1]),('age4',[0,0,0,0,1])]:
        X=np.c_[np.ones(5),x]
        pred=np.array([X@np.linalg.lstsq(X,v,rcond=None)[0] for v in y])
        error=(pred[::-1]-y)**2
        r.append([start,name,*np.sqrt(error.mean(axis=1)),np.sqrt(error.mean())])
d=pd.DataFrame(r,columns='baseline model held2023 held2024 pooled'.split())
d.to_csv(out/'model.csv',index=False)
print(d.pivot(index='model',columns='baseline',values='pooled').round(4))
