from pathlib import Path
import pandas as pd,numpy as np,re
from itertools import combinations
from scipy.stats import spearmanr
from statsmodels.api import OLS,add_constant
out=Path('outputs/host07')
root=Path('data/processed/m2_pdf_full')
d=pd.read_csv('outputs/host04/long.csv').rename(columns={'prefecture_code':'code','incidence_0_4_per_100k':'rate'})
jas=pd.read_csv(out/'jas.csv').set_index('code')
tfr=pd.read_csv(out/'fertility.csv').set_index('code')
p=d.pivot(index='code',columns='year',values='rate')
def response():
 s=(root/'wave26.txt').read_text().translate({ord('㻜')+k:ord('0')+k for k in range(-12,10)}).split('\n')
 data=[]
 for line in s[590:637]:
  v=line.split()
  code,n,r,miss=map(int,[v[0],v[2],v[3],v[4]])
  assert n==r+miss
  data.append([2019,code,n,r])
 s=(root/'2023_24.txt').read_text().split('\n')
 for line in s[341:383]:
  for code,n,r,pc in re.findall(r'(\d\d)\s+\S+[都府県道]\s+(\d+)\s+(\d+)\s+([.0-9]+)%',line):
   assert abs(int(r)/int(n)*100-float(pc))<.051
   data.append([2023,int(code),int(n),int(r)])
 a=pd.DataFrame(data,columns=['start','code','eligible','replied'])
 assert a.groupby('start')[['eligible','replied']].sum().values.tolist()==[[1745,1345],[1589,1272]],a.groupby('start').sum()
 assert len(a)==94 and not a.duplicated(['code','start']).any()
 a['coverage']=a.replied/a.eligible
 return a.set_index(['start','code']).sort_index()
def group_map():
 return {'jas_high':jas.query("group=='high'").index.tolist(),'jas_low':jas.query("group=='low'").index.tolist(),'Kinki7':list(range(24,31)),'Okinawa':[47],'mainland':list(range(2,47)),'other39':[i for i in range(2,47) if i not in jas.query("group=='high'").index]}
def panel():
 a=response();data=[]
 for start in [2019,2023]:
  q=a.loc[start].copy()
  q['tfr']=tfr['tfr'+str(start)]
  q['rate']=p[[start,start+1]].mean(axis=1)
  q['cases']=d[d.year.isin([start,start+1])].groupby('code').cases_total.sum()
  q['py']=(d[d.year.isin([start,start+1])].assign(py=lambda x:100000*x.cases_total/x.rate)).groupby('code').py.sum()
  q['pooled']=q.cases*1e5/q.py
  q['start']=start
  data.append(q.join(jas))
 return pd.concat(data).reset_index()
if __name__=='__main__':
 z=panel();z.to_csv(out/'panel.csv',index=False)
 groups=group_map()
 rows=[]
 for start,Q in z.groupby('start'):
  q=Q.set_index('code')
  for l,r in [('Okinawa','Kinki7'),('Okinawa','mainland'),('jas_high','jas_low'),('jas_high','other39')]:
   a=q.loc[groups[l]];b=q.loc[groups[r]]
   for k in [0,.5,1,2]:
    def f(x):return 1+k*(1/x.coverage-1)
    def mean(x):return (x.rate*f(x)).mean()
    def pooled(x):return (x.cases*f(x)).sum()/x.py.sum()*1e5
    rows.append([start,l,r,k,a.coverage.mean(),b.coverage.mean(),mean(a),mean(b),mean(a)/mean(b),pooled(a)/pooled(b)])
 r=pd.DataFrame(rows,columns='start left right k response_a response_b rate_a rate_b ratio pooled_ratio'.split())
 r.to_csv(out/'response.csv',index=False)
 print(r[r.k.isin([0,1])].round(4).to_string(index=False))
 a=groups['jas_high'];b=groups['jas_low']
 rows=[]
 def test(label,u):
  x=u.loc[a+b].values
  R=np.array([np.isin(np.arange(11),idx) for idx in combinations(range(11),6)])
  null=(R/6-(~R)/5)@np.log(x)
  loo=[u.loc[[j for j in a if j!=i]].mean()/u.loc[[j for j in b if j!=i]].mean() for i in a+b]
  rows.append([label,x[:6].mean(),x[6:].mean(),x[:6].mean()/x[6:].mean(),min(loo),max(loo),spearmanr(x,jas.loc[a+b].jas).statistic,np.mean(abs(null)>=abs(null[0])-1e-10)])
 for l,h in [(2003,2024),(2003,2010),(2011,2018),(2019,2020),(2021,2022),(2023,2024)]:
  test(f'{l}-{h}',p.loc[:,l:h].mean(axis=1))
 for t in [2019,2023]:
  q=z[z.start==t].set_index('code')
  test(f'{t}_inv_response',q.rate/q.coverage)
 r=pd.DataFrame(rows,columns='period high low ratio loo_min loo_max rho permutation'.split())
 print(r.round(4).to_string(index=False));r.to_csv(out/'tails.csv',index=False)
