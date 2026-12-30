import numpy as np,pandas as pd
from pathlib import Path
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
out=Path('outputs/host04')
h=pd.read_csv(out/'history.csv')
j=pd.read_csv(out/'japan_outcomes.csv')
rows=[]
for wave in (26,27,28):
 for phase in ('presentation','acute','month'):
  def counts(e):
   if wave<28:
    z=h[(h.wave==wave)&(h.phase==phase)&(h.endpoint==e)].iloc[0]
    return np.array([z.younger_cases,z.older_cases]),np.zeros(2,int)
   if e=='small':
    import re
    lines=Path('data/processed/m2_pdf_full/2023_24.txt').read_text().split('\n')
    start={'presentation':1980,'acute':2047,'month':2109}[phase]
    a=np.array([[int(v) for v in re.findall(r'\b[0-9]+\b',re.sub(r'\([^)]*\)','',line.split('歳')[-1].replace(',','')))] for line in lines[start-1:start+2]])
    assert np.array_equal(a[:,1:5].sum(1),a[:,5])
    return np.array([a[0,1],a[1:,1].sum()]),np.array([4934-a[0,0]+a[0,4],19803-a[1:,0].sum()+a[1:,4].sum()])
   name=phase if e!='valve' else ('valve_first' if phase=='presentation' else 'valve_'+phase)
   d=j[(j.phase==name)&(j.endpoint=={'medium_plus':'large','valve':'valve','any':'all'}[e])].iloc[:3]
   assert list(d.age)==['under1','1-2','3-4']
   a=np.array([d.iloc[0][['cases','n']].values,d.iloc[1:][['cases','n']].sum().values],int)
   return a[:,0],np.array([4934,19803])-a[:,1]
  for e in ['medium_plus','small']+(['any'] if wave==28 else []):
   c,mc=counts(e);v,mv=counts('valve')
   # log(RR_c/RR_v) variance for each age stratum = 1/C + 1/V - 2*overlap/(C*V)
   # zero overlap gives upper bound. Inflate SE using only observed events.
   se=np.sqrt((1/c+1/v).sum())
   ratio=c[0]*v[1]/(v[0]*c[1])
   floor=c[0]*v[1]/((v[0]+mv[0])*(c[1]+mc[1]))
   rows.append([wave,phase,e,ratio,floor,se,floor*np.exp(-1.96*se),min(1,2*norm.sf(np.log(floor)/se))])
d=pd.DataFrame(rows,columns='wave phase coronary ratio_detected floor se_upper lower95 p_upper'.split())
d['holm']=multipletests(d.p_upper,method='holm')[1]
d.to_csv(out/'contrast.csv',index=False);print(d.round(4))
