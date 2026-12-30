"""Post hoc audit. Run from project root with .venv/bin/python src/audit01.py."""
from pathlib import Path
from itertools import combinations, permutations
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from scipy.stats import hypergeom
from scipy.optimize import brentq

root=Path(__file__).resolve().parents[1]
tab=root/'outputs/tables'
out=root/'outputs/audit01'
out.mkdir(exist_ok=True)
def save(name,rows):
    df=pd.DataFrame(rows)
    df.to_csv(out/(name+'.csv'),index=False)
    print(df.round(5).to_string(index=False))

d=pd.read_csv(tab/'m5_coronary_bcr_tcr_summary.csv').sort_values('is_kd',ascending=False)
assert d.run_accession.nunique()==len(d)==15 and d.is_kd.sum()==8
base=root/'data/processed/m5_pilot/aws_extracted_w2/out/GSE64486'
reps=[]
trb=[]
stats=[]
for r in d.itertuples():
    run=r.run_accession
    t=pd.read_csv(base/run/'bcr'/f'{run}_report.tsv',sep='\t')
    h=t[t[['V','C','J']].apply(lambda x:x.str.startswith('IGH')).any(axis=1)
        & t.CDR3aa.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',na=False)]
    legacy=t[t[['V','C','J']].apply(lambda x:x.str.startswith('IGH')).any(axis=1)
             & ~t.CDR3aa.astype(str).str.contains(r'out_of_frame|\*|_|partial')]
    assert len(legacy)==r.IGH_clones and legacy['#count'].sum()==r.IGH_reads
    assert legacy.loc[~legacy.index.isin(h.index),'CDR3aa'].str.contains(r'\?').all()
    trb.append(set(t.loc[t.V.str.startswith('TRB') & t.CDR3aa.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',na=False),'CDR3aa']))
    counts=h.groupby('CDR3aa')['#count'].sum()
    reps.append(set(counts.index))
    n=counts.sum()
    stats.append(dict(run=run,group=r.group,excluded=len(legacy)-len(h),reads=n,
        expected_unique_46=hypergeom.sf(0,n,counts.values,46).sum() if n>=46 else np.nan,unique=len(counts),
        singletons=(counts==1).sum(),top_pct=100*counts.max()/n if n else np.nan,
        same_pair=(counts*(counts-1)).sum()/(n*(n-1)) if n>1 else np.nan))
save('within',stats)
def overlap(a,b):
    return sum(len(x)==len(y) and sum(i!=j for i,j in zip(x,y))<=1 for x in a for y in b)
print('KD unique per run summed',sum(map(len,reps[:8])))
print('KD cross-run pairs distance <=1',sum(overlap(a,b) for a,b in combinations(reps[:8],2)))
print('TRBV exact shared pairs',sum(len(a&b) for a,b in combinations(trb[:8],2)))
assert overlap({'CAR','CWW'},{'CAR','CAA'})==2
idx=np.array(list(combinations(range(15),8)))
results=[]
strict=pd.DataFrame(stats,index=d.index)
for name,x in dict(unique_aa=strict.unique,strict_RPM=strict.reads*1e6/d.qc_reads,depth=d.qc_reads,IGH_rows=d.IGH_clones,IGH_reads=d.IGH_reads,
        IGH_RPM=d.IGH_reads*1e6/d.qc_reads,light_RPM=(d.IGK_reads+d.IGL_reads)*1e6/d.qc_reads,
        TRB_RPM=d.TRB_reads*1e6/d.qc_reads).items():
    x=x.to_numpy()
    u=rankdata(x)[idx].sum(axis=1)-36
    pairs=(x[:8,None]>x[None,8:])+0.5*(x[:8,None]==x[None,8:])
    assert pairs.sum()==u[0]
    loo=[np.delete(pairs,i,axis=k).mean() for k in (0,1) for i in range(pairs.shape[k])]
    results.append(dict(metric=name,KD=np.median(x[:8]),control=np.median(x[8:]),
        auc=u[0]/56,p_exact=np.mean(abs(u-28)>=abs(u[0]-28)),loo_min=min(loo),loo_max=max(loo)))
save('contrast',results)
# One identical sequence, fixed fraction f in every KD library, independent read draws.
def power(f,depth):
    miss=(1-f)**depth
    return 1-miss.prod()-sum((1-v)*np.delete(miss,i).prod() for i,v in enumerate(miss))
save('scenario',[dict(draws=label,fraction=f,p_detect_two=power(f,n)) for label,n in
    [('reads',strict.reads.values[:8]),('quarter_proxy',np.maximum(1,strict.reads.values[:8]//4))]
    for f in [.0005,.001,.002,.005,.01,brentq(lambda f:power(f,n)-.95,0,1)]])
ages=[str(i)+'歳' for i in range(5)]+['5-9歳']
a=pd.read_csv(tab/'m4_age_incidence_2019_2024_complete.csv').pivot(index='age_group',columns='year',values='incidence_total').loc[ages]
assert a.loc[:,2019:2024].notna().all().all()
post=a[[2023,2024]].mean(axis=1)
ratios=pd.DataFrame({'age':ages})
for label,b in [('trough',a[[2021,2022]].mean(axis=1)),('base2019',a[2019])]:
    ratios[label]=(post/b).values
    for n in (6,5):
        ranks=rankdata(ratios[label][:n])
        scores=np.array(list(permutations(ranks)))@(np.arange(n)-(n-1)/2)
        print(label,n,'rho',np.corrcoef(ranks,np.arange(n))[0,1],'two-sided',np.mean(abs(scores)>=abs(scores[0])))
save('age',ratios)
save('pseudo_cohort',[dict(year0=y,sum_0_4=sum(a.loc[ages[i],y+i] for i in range(5)),
    relative_to_2019=sum(a.loc[ages[i],y+i] for i in range(5))/a[2019].iloc[:5].sum()) for y in [2019,2020]])
