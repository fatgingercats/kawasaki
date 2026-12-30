import pandas as pd,numpy as np,statsmodels.formula.api as sm
from statsmodels.stats.multitest import multipletests
from pathlib import Path
o=Path('outputs/host07')
a=pd.read_csv(o/'all46.csv').query('code<47').set_index('code')
a['score']=1000*a.jas
rows=[]
def fit(d,y,label,extra=''):
    b=d.assign(y=np.log(y))
    m=sm.ols('y~score+C(region)'+extra,b).fit(cov_type='HC3',use_t=True)
    rows.append([label,len(b),*np.exp([m.params.score,*m.conf_int().loc['score']]),m.pvalues.score])
fit(a,a.mean_rate,'base')
for key in [*a.name,*a.region.unique()]:
    b=a[(a.name!=key)&(a.region!=key)]
    fit(b,b.mean_rate,'omit '+key)
for k,b in pd.read_csv(o/'panel.csv').groupby('start'):
    c=a.join(b.set_index('code')[['pooled','coverage','tfr']])
    fit(c,c.pooled,str(k))
    fit(c,c.pooled,str(k)+' adjusted','+coverage+tfr')
w=pd.read_csv('outputs/host04/long.csv').pivot(index='prefecture_code',columns='year',values='incidence_0_4_per_100k')
pre=w[[2018,2019]].mean(axis=1)
low=w[[2020,2021,2022]].mean(axis=1)
late=w[[2023,2024]].mean(axis=1)
for k,x in zip(['low/pre','late/pre','late/low'],[low/pre,late/pre,late/low]):fit(a,x,k)
i=len(rows)
fit(a,w.loc[:,2018:2024].mean(axis=1),'KD')
d=pd.read_csv('outputs/tables/m2_niid_idwr_panel_clean.csv',usecols=['year','week','prefecture','disease','reports','reports_per_sentinel'])
names=pd.read_csv('data/processed/m2_panel/prefecture_year_panel.csv').drop_duplicates('prefecture_code').set_index('prefecture_idwr').prefecture_code
d=d.loc[d.year.between(2018,2024)&d.prefecture.ne('総数')&(d.week<=52)].copy()
d['code']=d.prefecture.map(names)
assert d.code.notna().all() and not d.duplicated(['code','year','week','disease']).any()
for disease,t in d.groupby('disease'):
    if len(t)!=47*7*52 or ((t.reports>0)&t.reports_per_sentinel.isna()).any():continue
    v=t.groupby(['code','year']).reports_per_sentinel.sum().unstack()
    if (v>0).all().all():fit(a,v.mean(axis=1),disease)
r=pd.DataFrame(rows,columns=['label','n','ratio','lo','hi','p'])
r.loc[i:,'q']=multipletests(r.loc[i:,'p'],method='fdr_bh')[1]
r.to_csv(o/'adjust.csv',index=False)
print(r.iloc[[0,2,*range(46,len(r))]].round(4).to_string(index=False))
