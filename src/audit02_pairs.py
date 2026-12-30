from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
base=Path('data/processed/m5_pilot')
out=Path('outputs/audit02')
manifest=pd.read_csv('outputs/tables/m5_pilot_sample_manifest.csv')
cor=pd.read_csv('outputs/audit01/within.csv')
rng=np.random.default_rng(20261228)
def read(path,run):
    t=pd.read_csv(path/run/'bcr'/f'{run}_report.tsv' if path!=base else base/'bcr'/run/f'{run}_report.tsv',sep='\t')
    h=t[t.V.str.startswith('IGH')&t.CDR3aa.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',na=False)].copy()
    h['run']=run
    return h
def collapse(t):
    z=t.groupby(['CDR3aa','run'])['#count'].sum().reset_index()
    return z.groupby('CDR3aa').run.nunique().ge(2).sum()
res=[]
for group in ['KD','NC']:
    runs=manifest[(manifest.cohort=='SRP594059')&(manifest.group==group)].run_accession
    d=pd.concat([read(base,r) for r in runs])
    common=d.groupby('CDR3nt').run.nunique()
    private=d[~d.CDR3nt.isin(common[common>1].index)]
    for label,t in [('all',d),('exclude_shared_nt',private)]:
        arrays=[]
        for run,x in t.groupby('run'):
            v=x.groupby('CDR3aa')['#count'].sum()
            arrays.append((v.index.to_numpy(),v.cumsum().values/v.sum()))
        hits=[]
        for j in range(1000):
            seen=set();shared=set()
            for i,n in zip(rng.permutation(len(arrays)),cor.reads[:8]):
                seq,cdf=arrays[i]
                obs=set(seq[np.searchsorted(cdf,rng.random(n))])
                shared.update(seen&obs);seen.update(obs)
            hits.append(len(shared))
        res.append([group,label,len(t),collapse(t),np.mean(hits),np.mean(np.array(hits)==0)])
df=pd.DataFrame(res,columns='group filter rows shared9 mean8 zero8'.split())
print(df)
df.to_csv(out/'nt_sensitivity.csv',index=False)
d=pd.concat([read(base/'aws_extracted_w2/out/GSE64486',r) for r in cor.run[:8]])
d=d[d.J.str.startswith('IGHJ')].copy()
for k in ['V','J']:d[k]=d[k].str.split('*',regex=False).str[0]
d['length']=d.CDR3aa.str.len()
d=d.sort_values('#count',ascending=False).drop_duplicates(['run','V','J','CDR3aa']).reset_index(drop=True)
records=[]
for threshold in [1,2,3]:
    for mindna in [1,2]:
        null=np.zeros(5001,int)
        byrun={}
        for _,g in d[d['#count']>=threshold].groupby(['V','J','length']):
            if len(g)<2:continue
            runs=g.run.to_numpy()
            candidates=[]
            for i,j in combinations(range(len(g)),2):
                a,b=g.iloc[i],g.iloc[j]
                if sum(x!=y for x,y in zip(a.CDR3aa,b.CDR3aa))!=1:continue
                if sum(x!=y for x,y in zip(a.CDR3nt,b.CDR3nt))<mindna:continue
                candidates.append((i,j))
                if runs[i]==runs[j]:byrun[runs[i]]=byrun.get(runs[i],0)+1
            if candidates:
                labels=np.array([runs]+[rng.permutation(runs) for _ in range(5000)])
                for i,j in candidates:null+=(labels[:,i]==labels[:,j])
        records.append([threshold,mindna,null[0],len(byrun),max(byrun.values(),default=0),null[1:].mean(),(null>=null[0]).mean()])
x=pd.DataFrame(records,columns='min_reads min_nt observed n_runs max_per_run null_mean upper_p'.split())
print(x)
x.to_csv(out/'near_pairs.csv',index=False)
