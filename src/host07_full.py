from host07_panel import *
import zipfile,xml.etree.ElementTree as ET
from scipy.stats import rankdata
def load_s3():
 z=zipfile.ZipFile('data/raw/host07/jas_s3.xlsx')
 strings=[''.join(x.itertext()).strip() for x in ET.fromstring(z.read('xl/sharedStrings.xml'))]
 rows=[]
 for row in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//{*}row'):
  r={}
  for c in row.findall('{*}c'):
   v=c.findtext('{*}v')
   if v:r[c.get('r')[0]]=strings[int(v)] if c.get('t')=='s' else float(v)
  if not isinstance(r.get('B'),float):continue
  if 'A' in r:region=r['A']
  rows.append([int(r['B']),region]+[r[k] for k in 'CDEFGHI'])
 x=pd.DataFrame(rows,columns='code region name min q1 median jas q3 max'.split()).set_index('code').sort_index()
 assert list(x.index)==list(range(2,48))
 assert list(jas.index[abs(x.loc[jas.index].jas-jas.jas)>.00006])==[29,30,47]
 return x
def permutation(frame,y,ind,within,rng,N=50000):
 x=frame[ind].values*1000
 logy=np.log(y.values)
 by=frame.region if within else pd.Series('all',index=frame.index)
 a=np.zeros_like(x);b=np.zeros_like(x);sims=np.zeros(N)
 for key,g in frame.groupby(by):
  j=frame.index.get_indexer(g.index)
  a[j]=x[j]-x[j].mean();b[j]=logy[j]-logy[j].mean()
  sims+=a[j][rng.random((N,len(j))).argsort(1)]@b[j]
 slope=a@b/(a@a)
 pv=(1+np.sum(abs(sims)>=abs(a@b)-1e-10))/(N+1)
 return np.exp(slope),pv,a@b/np.linalg.norm(a)/np.linalg.norm(b)
if __name__=='__main__':
 x=load_s3()
 x['mean_rate']=p.mean(axis=1)
 x.to_csv(out/'all46.csv')
 print(x.groupby('region')[['jas','mean_rate']].mean())
 rng=np.random.default_rng(7620)
 rows=[]
 for tag,sel in [('all46',x),('main45',x.drop(47)),('holdout34',x.drop(jas.index))]:
  for period,l,h in [('all',2003,2024),('pre',2003,2019),('trough',2020,2022),('post',2023,2024)]:
   y=p.loc[sel.index,l:h].mean(axis=1)
   for ind in ['jas','median']:
    for within in [False,True]:
     rr,pval,r=permutation(sel,y,ind,within,rng)
     rows.append([tag,period,ind,within,rr,r,pval,spearmanr(sel[ind],y).statistic])
 df=pd.DataFrame(rows,columns='set period measure within rr_per_001 r empirical_p raw_rho'.split())
 df.to_csv(out/'full.csv',index=False)
 print(df.query("measure=='jas' and period=='all'").round(5).to_string(index=False))
