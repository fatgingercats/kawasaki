"""Within-library positive control. Counts split after assembly."""
import numpy as np,pandas as pd
from pathlib import Path
out=Path('outputs/audit03')
rng=np.random.default_rng(28493229)
base=Path('data/processed/m5_pilot/aws_extracted_w2/out/GSE64486')
rows=[]
for r in pd.read_csv('outputs/audit01/within.csv').itertuples():
    d=pd.read_csv(base/r.run/'bcr'/(r.run+'_report.tsv'),sep='\t')
    t=d[d[['V','C','J']].apply(lambda x:x.str.startswith('IGH')).any(axis=1)&d.CDR3aa.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',na=False)]
    counts=t.groupby('CDR3aa')['#count'].sum().astype(int).values
    assert counts.sum()==r.reads
    if r.reads<46:continue
    a=rng.multivariate_hypergeometric(counts,23,size=5000)
    b=np.array([rng.multivariate_hypergeometric(counts-x,23) for x in a])
    shared=((a>0)&(b>0)).sum(axis=1)
    rows.append([r.run,r.group,r.reads,shared.mean(),(shared==0).mean()])
df=pd.DataFrame(rows,columns='run group reads mean_shared p_zero'.split())
print(df)
df.to_csv(out/'split.csv',index=False)
