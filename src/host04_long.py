import pypdf,pandas as pd,numpy as np,re
from scipy.stats import spearmanr
from pathlib import Path
out=Path('outputs/host04')
reg=pd.read_csv('outputs/tables/m1_jichi_survey_files.csv').set_index('text')
rows=[]
for w,j in zip(range(19,26),[8,9,10,11,11,11,11]):
 t=pypdf.PdfReader(reg.loc[f'第{w}回川崎病全国調査成績','raw_path']).pages[j].extract_text().translate({ord('㻜')+k:ord('0')+k for k in range(-5,10)})
 for l in t.splitlines():
  m=re.match(r'^[㻌 ]*(\d+)[:㻦]',l)
  if not m or int(m[1])>47:continue
  if len(l.replace(",","").split())<17:
   parts=re.findall(r'\d+\.\d',''.join(l.split()[1:]))
   assert len(parts)==4
   fixed=[]
   for tok in parts:
    options=[]
    for h in [2,3]:
     for b in [2,3]:
      for c in [2,3]:
       if h+b+c>len(tok)-4:continue
       if tok[h]=='0' or tok[h+b]=='0':continue
       n,male,female,rate=int(tok[:h]),int(tok[h:h+b]),int(tok[h+b:h+b+c]),float(tok[h+b+c:])
       if n==male+female and 50<rate<450 and .3<male/n<.8:options.append((n,male,female,rate))
    assert len(options)==1,(tok,options)
    fixed.extend(options[0])
   l=' '.join(map(str,fixed))
  vals=np.array(l.replace(',','').split()[-16:],float).reshape(4,4)
  assert (vals[:,0]==vals[:,1]+vals[:,2]).all(),l
  for k,v in enumerate(vals):
   rows.append([int(m[1]),2003+2*(w-19)+k,*v])
prev=pd.read_csv(out/'prefecture.csv')
a=pd.DataFrame(rows,columns=prev.columns)
print(a.groupby('year').size())
assert len(a)==47*28
assert a.groupby(['prefecture_code','year']).cases_total.nunique().max()==1
d=pd.concat([a.drop_duplicates(['prefecture_code','year'],keep='last'),prev[prev.year>2018]])
assert len(d)==47*22
nation=pd.read_csv('outputs/tables/m4_japan_annual_kd_series.csv').set_index('year')
gap=nation.loc[2003:2024].cases_total-d.groupby('year').cases_total.sum()
print('gap',gap.values)
assert gap.loc[2013]==66 and gap.loc[2014]==49 and gap.drop([2013,2014]).abs().max()<=5
d.to_csv(out/'long.csv',index=False)
z=d.pivot(index='prefecture_code',columns='year',values=d.columns[-1])
def avg(i,j):return z.loc[:,i:j].mean(axis=1)
# pseudo-shock centered at year t; use disjoint windows
rows=[]
for t in range(2008,2021):
 early=avg(t-5,t-3);late=avg(t-2,t-1);low=avg(t,t+2);post=avg(t+3,t+4)
 def rho(a,b):return spearmanr(a,b).statistic
 rows.append([t,rho(late/low,post/low),rho(early/low,post/late),rho(late/low,post/early),rho(early,post),np.median(low/late),np.median(post/late)])
r=pd.DataFrame(rows,columns='start shared splitA splitB stable trough post'.split())
print(r.round(3));r.to_csv(out/'placebo.csv',index=False)
for i,j in [(2003,2008),(2009,2014),(2015,2019)]:
 print(i,spearmanr(avg(i,j),avg(2023,2024)))
