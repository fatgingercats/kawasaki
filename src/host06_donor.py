from pathlib import Path
import pandas as pd,numpy as np
from itertools import combinations
from statsmodels.stats.multitest import multipletests
f=Path('outputs/m6_heart');out=Path('outputs/host06')
x=pd.read_csv(f/'hill2022_pseudobulk.csv.gz',index_col=0)
m=pd.read_csv(f/'hill2022_meta.csv')
rows=[]
for target,genes in [('vascular associated smooth muscle cell',['ELN','FBLN5','SKIL','PROCR','NT5E']),('arterial_EC_sub',['NOX4'])]:
 meta=m.loc[m.comp==target].set_index('donor_id')
 for ref in ['endocardial cell','pericyte','fibroblast of cardiac tissue','all_vascular_EC','none']:
  ids=[i for i in meta.index if ref=='none' or i+'|'+ref in x.columns]
  for label in ['all','CHD','drop_TOF','cells50']:
   ix=[i for i in ids if label=='all' or label=='CHD' and 'cardiomyopathy' not in meta.loc[i,'disease'] or label=='drop_TOF' and meta.loc[i,'disease']!='tetralogy of fallot' or label=='cells50' and meta.loc[i,'n_cells']>=50]
   z=meta.loc[ix];y=(z.age_yr<1).values
   if not (y.any() and (~y).any()):continue
   W=np.array([np.isin(np.arange(len(ix)),j) for j in combinations(range(len(ix)),y.sum())])
   W=W/y.sum()-(~W)/(~y).sum()
   for gene in genes:
    vals=np.array([x.at[gene,i+'|'+target]-(0 if ref=='none' else x.at[gene,i+'|'+ref]) for i in ix])
    delta=vals[y].mean()-vals[~y].mean()
    shifts=W@vals
    pv=np.mean(abs(shifts)>=abs(delta)-1e-9)
    loo=[np.delete(vals,k)[np.delete(y,k)].mean()-np.delete(vals,k)[~np.delete(y,k)].mean() for k in range(len(ix))] if min(y.sum(),(~y).sum())>1 else [np.nan]
    rows.append([gene,ref,label,y.sum(),(~y).sum(),delta,pv,len(W),min(loo),max(loo)])
r=pd.DataFrame(rows,columns='gene reference subset infants children delta exact_p permutations loo_low loo_high'.split())
r['holm6']=r.groupby(['reference','subset']).exact_p.transform(lambda p:multipletests(p,method='holm')[1])
r.to_csv(out/'donor.csv',index=False)
print(r.query("reference=='endocardial cell' and subset in ['all','CHD']").round(4).to_string(index=False))
print(r.query("subset=='all'").pivot(index='gene',columns='reference',values='delta').round(2).to_string())
