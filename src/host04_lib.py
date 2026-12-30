import csv,gzip,re
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu,wilcoxon
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as sm
raw=Path('data/raw/m3_omics')
out=Path('outputs/host04')
genes='ITPKC FCGR2A BLK CASP3 CD40 FAM167A'.split()
ann=raw/'platforms/GPL10558.annot.gz'
j=next(i for i,l in enumerate(gzip.open(ann,'rt')) if l.startswith('ID\t'))
a=pd.read_csv(ann,sep='\t',skiprows=j,usecols=['ID','Gene symbol']).set_index('ID')
def matrix(id):
 f=raw/f'geo/GSE{id}_series_matrix.txt.gz'
 info={}
 for i,l in enumerate(gzip.open(f,'rt')):
  if l.startswith('!series_matrix_table_begin'):break
  r=next(csv.reader([l],delimiter='\t'))
  if not r:continue
  if r[0]=='!Sample_geo_accession':ids=r[1:]
  if r[0]=='!Sample_characteristics_ch1':info[r[1].split(': ')[0]]=[v.split(': ',1)[-1] for v in r[1:]]
 m=pd.DataFrame(info,index=ids)
 v=pd.read_csv(f,sep='\t',skiprows=i+1,index_col=0,comment='!').join(a)
 v=v.groupby('Gene symbol').median().T
 return m.join(v)
from scipy import sparse,stats
from itertools import combinations
def paths(x):
 x=x.loc[:,x.std()>0].dropna(axis=1)
 z=(x-x.mean())/x.std()
 names=[];i=[];j=[];w=[]
 for line in open(raw/'reactome/ReactomePathways.gmt'):
  name,id,*gl=line.strip().split('\t')
  idx=z.columns.get_indexer(sorted(set(gl)));idx=idx[idx>=0]
  if 10<=len(idx)<=250 and len(idx)>=len(gl)*.5:
   i.extend([len(names)]*len(idx));j.extend(idx);w.extend([1/len(idx)]*len(idx));names.append(id+' '+name)
 return pd.DataFrame((sparse.csr_matrix((w,(i,j)),shape=(len(names),len(z.columns)))@z.values.T).T,index=x.index,columns=names)
def run(x,y,cov,name,exact=False,perm=5000):
 # partial correlation; residual permutations Freedman-Lane
 rng=np.random.default_rng(6391)
 Q=np.linalg.qr(cov)[0]
 def res(a):return a-Q@(Q.T@a)
 def unit(a):return a/np.maximum(np.linalg.norm(a,axis=0),1e-12)
 d=res(x.values);z=unit(d);v=unit(res(y[:,None])).ravel()
 r=v@z;df=len(y)-len(Q.T)-1
 p=2*stats.t.sf(abs(r)*np.sqrt(df/np.maximum(1-r*r,1e-14)),df)
 tab=pd.DataFrame(dict(feature=x.columns,r=r,p=p,q=multipletests(p,method='fdr_bh')[1]))
 if perm:
  hit=np.zeros(len(r));mx=hit.copy();n=0
  if exact:
   U=np.array([np.isin(np.arange(len(y)),ix) for ix in combinations(range(len(y)),int(y.sum()))],float)
   perm=len(U)
  for k in range(0,perm,100):
   b=min(100,perm-k)
   if exact:score=unit(res(U[k:k+b].T)).T@z
   else:
    e=d[rng.random((b,len(y))).argsort(1)]
    score=(v@e)/np.sqrt(np.maximum((e**2).sum(1)-((Q.T@e)**2).sum(1),1e-15))
   hit+=(abs(score)>=abs(r)-1e-10).sum(0)
   mx+=(abs(score).max(1)[:,None]>=abs(r)-1e-10).sum(0);n+=b
  off=int(not exact);tab['emp']=(hit+off)/(n+off);tab['maxT']=(mx+off)/(n+off)
 tab=tab.sort_values('p');tab.to_csv(out/(name+'.csv'),index=False)
 print(name,len(tab),sum(tab.q<.05),tab.head(4).to_string(index=False),flush=True)
