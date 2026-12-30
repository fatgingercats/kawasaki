from pathlib import Path
import pandas as pd
o=Path('outputs/host08')
o.mkdir(exist_ok=True)
d=pd.read_csv('outputs/host04/long.csv').rename(columns={'prefecture_code':'code','cases_total':'n','incidence_0_4_per_100k':'rate'})
assert len(d)==47*22 and not d.duplicated(['year','code']).any() and (d.rate>0).all()
d['py']=1e5*d.n/d.rate
d['rank']=d.groupby('year').rate.rank(ascending=False)
def pooled(t):return t.n.sum()*1e5/t.py.sum()
def group(c):
    return [c[c.code==1],c[c.code>1],c[c.code.between(2,7)],c[c.code==2]]
def compare(c):
    a,b,e,f=map(pooled,group(c))
    return [a,b,e,f,a/b,a/e,a/f]
years=pd.DataFrame([[y,x.loc[x.code==1,'rank'].iloc[0],*compare(x)] for y,x in d.groupby('year')],columns=['year','rank','Hokkaido','rest','Tohoku','Aomori','vs_rest','vs_Tohoku','vs_Aomori'])
years.to_csv(o/'years.csv',index=False)
print(years.round(2).to_string(index=False))
for l,h in [(2003,2024),(2003,2019),(2020,2022),(2023,2024)]:
    a=d[d.year.between(l,h)]
    rates=a.groupby('code').n.sum()/a.groupby('code').py.sum()
    print(l,h,rates.rank(ascending=False)[1],*map(lambda x:round(x,4),compare(a)),(years.year.between(l,h)&(years.vs_rest>1)).sum())
rows=[]
for y,b in pd.read_csv('outputs/host07/panel.csv').groupby('start'):
    for k in [0,.5,1]:
        a=b.assign(n=b.cases*(1+k*(1/b.coverage-1)))
        rows.append([y,k,*compare(a)])
r=pd.DataFrame(rows,columns=['start','k',*years.columns[2:]])
r.to_csv(o/'response.csv',index=False)
print(r.round(3).to_string(index=False))
import numpy as np
v=years.iloc[:,2:6].to_numpy()
weights=d[d.code==1].sort_values('year').py.to_numpy()
for name,w in [('equal',np.ones(len(v))),('Hokkaido',weights)]:
    rates=np.average(v,axis=0,weights=w)
    print(name,rates,rates[0]/rates[1:])
for x in years.columns[-3:]:
    b=years[x].to_numpy()
    loo=[np.delete(b,[i,i+1]).mean() for i in range(0,22,2)]
    print(x,(b>1).sum(),min(loo),max(loo))
