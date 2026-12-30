import pypdf,pandas as pd,numpy as np,re
from scipy.stats import spearmanr,rankdata
from pathlib import Path
out=Path('outputs/host04')
f=pd.read_csv('outputs/tables/m1_jichi_survey_files.csv').set_index('text').loc['第25回川崎病全国調査成績','raw_path']
t=pypdf.PdfReader(f).pages[11].extract_text().translate({ord('㻜')+k:ord('0')+k for k in range(-5,10)})
rows=[]
for line in t.splitlines():
 m=re.match(r'^㻌?(\d+)㻦',line)
 if not m or int(m[1])>47:continue
 vals=np.array(line.replace(',','').split()[-16:],float).reshape(4,4)
 for j,v in enumerate(vals):
  assert v[0]==v[1]+v[2]
  rows.append([int(m[1]),2015+j,*v])
panel=pd.read_csv('data/processed/m2_panel/prefecture_year_panel.csv')
cols=['prefecture_code','year','cases_total','cases_male','cases_female','incidence_0_4_per_100k']
d=pd.concat([pd.DataFrame(rows,columns=cols),panel[cols]])
assert len(d)==470 and not d.duplicated(cols[:2]).any()
print(d.groupby('year').cases_total.sum())
assert list(d.groupby('year').cases_total.sum()[:4])==[16319,15269,15162,17362]
d.to_csv(out/'prefecture.csv',index=False)
w=d.pivot(index='prefecture_code',columns='year',values=cols[-1])
rng=np.random.default_rng(2019)
res=[]
def test(label,x,y):
 a,b=rankdata(x),rankdata(y);a-=a.mean();b-=b.mean()
 rho=a@b/np.linalg.norm(a)/np.linalg.norm(b)
 null=a[rng.random((20000,len(a))).argsort(axis=1)]@b/np.linalg.norm(a)/np.linalg.norm(b)
 loo=[spearmanr(np.delete(a,i),np.delete(b,i)).statistic for i in range(len(a))]
 res.append([label,rho,(1+sum(abs(null)>=abs(rho)-1e-12))/20001,min(loo),max(loo)])
def avg(i,j):return w.loc[:,i:j].mean(axis=1)
early=avg(2015,2017);late=avg(2018,2019);low=avg(2020,2022);post=avg(2023,2024)
test('pre_post',avg(2015,2019),post)
test('pre_low',avg(2015,2019),low)
test('low_post',low,post)
test('shared_low',late/low,post/low)
test('shared_pre',late/low,post/late)
test('split1',early/low,post/late)
test('split2',late/low,post/early)
test('split3',w[2019]/w[2020],post/avg(2017,2018))
test('trough_free',w[2019]/w[2020],post/avg(2021,2022))
r=pd.DataFrame(res,columns='test rho p loo_min loo_max'.split())
print(r);r.to_csv(out/'geotests.csv',index=False)
