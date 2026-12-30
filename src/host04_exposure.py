from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
out=Path('outputs/host04')
d=pd.read_csv('outputs/tables/m2_niid_idwr_panel_clean.csv',usecols=['year','week','prefecture','disease','reports','reports_per_sentinel'])
d=d.loc[d.year.between(2018,2024)&d.prefecture.ne('総数')&(d.week<=52)].copy()
names=pd.read_csv('data/processed/m2_panel/prefecture_year_panel.csv').drop_duplicates('prefecture_code').set_index('prefecture_idwr').prefecture_code
d['region']=d.prefecture.map(names)
assert d.region.notna().all()
assert not d.duplicated(['region','disease','year','week']).any()
w=pd.read_csv(out/'long.csv').pivot(index='prefecture_code',columns='year',values='incidence_0_4_per_100k')
def metrics(x):
 pre=x[[2018,2019]].mean(axis=1);low=x[[2020,2021,2022]].mean(axis=1);late=x[[2023,2024]].mean(axis=1)
 return [np.log(low/pre),np.log(late/pre),np.log(late/low),np.log(x[2020]/x[2019])]
rows=[]
for disease,t in d.groupby('disease'):
 if len(t)!=47*7*52:continue
 if ((t.reports>0)&t.reports_per_sentinel.isna()).any():continue
 # Suppress sparse diseases; unreported weeks counted as 0
 v=t.groupby(['region','year']).reports_per_sentinel.sum().unstack()
 if (v<=0).any().any():continue
 for lab,a,b in zip(['low_pre','late_pre','late_low','2020_2019'],metrics(w),metrics(v)):
  r,p=spearmanr(a,b)
  rows.append([disease,lab,r,p])
df=pd.DataFrame(rows,columns=['disease','contrast','rho','p'])
print(len(df))
if len(df):
 df['q']=multipletests(df.p,method='fdr_bh')[1]
 df.sort_values('p').to_csv(out/'exposure.csv',index=False)
 print(df.nsmallest(6,'p'))
else:print(d.groupby('disease').size())
