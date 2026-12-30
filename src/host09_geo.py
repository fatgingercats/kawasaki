from host09_scan import O
import pandas as pd,numpy as np
a=pd.read_csv('outputs/host07/all46.csv').query('code<47').set_index('code')
w=pd.read_csv('outputs/host04/long.csv').pivot(index='prefecture_code',columns='year',values='incidence_0_4_per_100k').loc[a.index]
def center(v,g):return v-v.groupby(g).transform('mean')
rows=[]
for subset,b in [('45',a),('withoutIwate',a.drop(3)),('34',a.drop(pd.read_csv('outputs/host07/jas.csv').code,errors='ignore'))]:
    g=b.region
    b=b[g.groupby(g).transform('size')>=2]
    g=b.region
    for feature in ['jas','median']:
        x=center(b[feature]*1000,g)
        for start,end in [(2003,2013),(2014,2019),(2020,2022),(2023,2024),(2003,2024)]:
            y=center(np.log(w.loc[b.index,start:end].mean(axis=1)),g)
            old=center(np.log(w.loc[b.index,2003:2013].mean(axis=1)),g)
            for mod in (['zero','jas','old','old+jas'] if start>2013 else ['zero','jas']):
                for region in g.unique():
                    test=g==region
                    X=np.column_stack([v for s,v in [('old',old),('jas',x)] if s in mod] or [x*0])
                    beta=np.linalg.lstsq(X[~test],y[~test],rcond=None)[0]
                    err=(y[test]-X[test]@beta)
                    rows.append([subset,feature,start,end,mod,region,test.sum(),err@err,abs(err).sum()])
z=pd.DataFrame(rows,columns='subset feature start end model region n sse sae'.split())
z.to_csv(O/'folds.csv',index=False)
r=z.groupby(['subset','feature','start','end','model'])[['n','sse','sae']].sum()
r['rmse']=np.sqrt(r.sse/r.n)
r['mae']=r.sae/r.n
r.to_csv(O/'forecast.csv')
print(r.rmse.unstack().query('feature=="jas"').round(4))
f=z[(z.start==2003)&(z.end==2024)&(z.feature=='jas')&(z.subset=='45')].pivot(index='region',columns='model',values='sse')
print(f.round(4))
