from host04_lib import *
d=pd.read_csv('outputs/tables/m2_niid_idwr_panel_clean.csv',usecols=['year','week','prefecture','disease','reports_per_sentinel'])
d=d.loc[d.year.between(2018,2024)&d.prefecture.ne('総数')&(d.week<=52)]
d['code']=d.prefecture.map(pd.read_csv('data/processed/m2_panel/prefecture_year_panel.csv').drop_duplicates('prefecture_code').set_index('prefecture_idwr').prefecture_code)
v=d.groupby(['code','disease','year']).reports_per_sentinel.sum().unstack().loc[(slice(None),pd.read_csv(out/'exposure.csv').disease.unique()),:]
w=pd.read_csv(out/'long.csv').pivot(index='prefecture_code',columns='year',values='incidence_0_4_per_100k')
rows=[]
for years,base in [([2020],[2019]),([2021],[2020]),([2022],[2021]),([2023],[2022]),([2024],[2023]),([2020,2021,2022],[2018,2019]),([2023,2024],[2020,2021,2022]),([2023,2024],[2018,2019])]:
 def delta(f):return np.log(f[years].mean(axis=1)/f[base].mean(axis=1))
 a=delta(v).unstack().rank(pct=True);b=delta(w)
 for label,z in [('all',a),('drop_top3',a.drop(columns=['水痘','ヘルパンギーナ','手足口病']))]:
  r,p=stats.spearmanr(z.mean(axis=1),b)
  rows.append([str(years),str(base),label,r,p])
x=pd.DataFrame(rows,columns=['post','base','set','rho','p']);x['q']=multipletests(x.p,method='fdr_bh')[1]
print(x.round(4));x.to_csv(out/'cluster.csv',index=False)
