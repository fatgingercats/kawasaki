import pandas as pd,numpy as np
from itertools import product
from pathlib import Path
f=Path('outputs/m7_hitandrun')
d=pd.read_csv(f/'gse168732/gse168732_sample_summary.csv')
assert len(d)==15 and d.donor.nunique()==9
a=d[d.group!='HC'].pivot(index='donor',columns='group',values='pb_pct')
a['change']=a.KD_post-a.KD_pre
print(a)
s=np.array(list(product([1,-1],repeat=len(a))))
print('exact paired sign flips',np.mean(abs(s@a.change.values)>=abs(a.change.sum())-1e-9))
print(d.groupby('group')[['PB','PB_prolif','n_pb_bcr']].sum())
for col in ['n_pb_bcr','PB']:
 print(col,d.nlargest(3,col)[col].sum()/d[col].sum())
a.to_csv('outputs/host06/paired.csv')
st=pd.read_csv(f/'stool/prjna1370643_sample_manifest.csv')
print(st.groupby('group').qc_reads.agg(['size','median']))
print('zero of five, upper one-sided 95%',1-.05**.2)
p=(311+2*26)/(1097*2)
for odds in [1.09,1.21,1.34]:print('ORAI1',p,odds,(1+p*(odds-1))**2)
