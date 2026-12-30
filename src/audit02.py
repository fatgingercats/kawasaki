"""Exploratory follow-up, deterministic resampling. Run from repo root."""
import gzip,csv
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as sm
out=Path('outputs/audit02')
out.mkdir(exist_ok=True)
tab=Path('outputs/tables')
geo=Path('data/raw/m3_omics/geo')
rng=np.random.default_rng(20261228)
def save(name,d):
    d.to_csv(out/(name+'.csv'),index=False)
    print(d.round(4).to_string(index=False))
scores=pd.read_csv(tab/'m3_host_pathway_scores_and_subtypes.csv')
rows=[]
for g in ['GSE73461','GSE255555','GSE178491','GSE167028']:
    if g=='GSE178491':
        meta={}
        for line in gzip.open(geo/(g+'_family.soft.gz'),'rt'):
            if line.startswith('^SAMPLE = '):
                key=line.strip().split()[-1]
                meta[key]={}
            if line.startswith("!Sample_title = "):meta[key]["id"]=line.strip().split("[")[-1].rstrip("]")
            if line.startswith('!Sample_characteristics_ch1 = '):
                k,v=line.strip().split(' = ',1)[1].split(': ',1)
                meta[key][k]=v
        m=pd.DataFrame(meta).T.set_index("id")
        m=m[m['disease stage'].str.lower()=='acute'].copy()
        m['group']=m.disease.replace({'Kawasaki Disease':'KD'})
    else:
        meta={}
        for r in csv.reader(gzip.open(geo/(g+'_series_matrix.txt.gz'),'rt'),delimiter='\t'):
            if not r:continue
            if r[0]=='!Sample_geo_accession':ids=r[1:]
            if r[0]=='!Sample_title':titles=[x.split(': ')[-1] for x in r[1:]]
            if r[0]=='!Sample_characteristics_ch1':
                meta[r[1].split(': ')[0]]=[s.split(': ',1)[1] for s in r[1:]]
            if r[0]=='!series_matrix_table_begin':break
        m=pd.DataFrame(meta,index=ids if g=='GSE73461' else titles)
        m['group']=m[{'GSE73461':'category','GSE255555':'diagnosis','GSE167028':'disease group'}[g]].str.replace(r' \(.*','',regex=True).replace({'MISC_MYO':'MISC'})
    s=scores[scores.accession==g].pivot(index='sample',columns='axis',values='score')
    m=m.join(s[['il1','neutrophil']]).dropna(subset=['il1','neutrophil'])
    assert m.index.is_unique and len(m)>20,g
    m.to_csv(out/(g+'.csv'))
    for c in sorted(set(m.group)-{'KD','Uncertain','other','CTL'}):
        a=m[m.group.isin(['KD',c])].copy()
        a['kd']=(a.group=='KD').astype(int)
        x=a.il1[a.kd==1];y=a.il1[a.kd==0]
        u,p=mannwhitneyu(x,y)
        cov={'GSE73461':'gender','GSE255555':'site','GSE178491':'cdna prep'}.get(g)
        if cov:a['batch']=a[cov]
        formula='il1 ~ kd + neutrophil'+(' + C(batch)' if cov else '')
        b=a[a.groupby('batch').kd.transform('nunique')==2] if cov else a
        valid=False
        if len(b)>5:
            fit=sm.ols(formula,b).fit(cov_type='HC3')
            valid=fit.model.rank==fit.model.exog.shape[1] and fit.get_influence().hat_matrix_diag.max()<.99999
        rows.append([g,c,len(x),len(y),len(b),u/len(x)/len(y),p,fit.params.kd if valid else np.nan,fit.pvalues.kd if valid else np.nan])
r=pd.DataFrame(rows,columns='geo comparator KD n overlap_n AUC p adj_beta adj_p'.split())
for col in ['p','adj_p']:
    ok=r[col].notna()
    r.loc[ok,col+'BH']=multipletests(r.loc[ok,col],method='fdr_bh')[1]
save('IL1',r)
mr=pd.read_csv(tab/'m1_mr_all_results.csv')
mr=mr[(mr.method=='IVW')&mr.outcome.str.startswith('Kawasaki')][['exposure','outcome','beta','pval']].copy()
mr['q12']=multipletests(mr.pval,method='fdr_bh')[1]
save('MR',mr)
col=pd.read_csv(tab/'m1_coloc_and_cross_disease.csv')
print(col.groupby('exposure').pp_h4.agg(['count','max']))
# Empirical positive benchmark. Sample from observed reads with replacement.
manifest=pd.read_csv(tab/'m5_pilot_sample_manifest.csv')
depth=pd.read_csv('outputs/audit01/within.csv').reads.values[:8]
assert len(depth)==8 and min(depth)==46
benchmark=[]
for group in ['KD','NC']:
    runs=manifest[(manifest.cohort=='SRP594059')&(manifest.group==group)].run_accession
    assert len(runs)==9
    dist=[]
    for run in runs:
        t=pd.read_csv(f'data/processed/m5_pilot/bcr/{run}/{run}_report.tsv',sep='\t')
        h=t[t.V.str.startswith('IGH')&t.CDR3aa.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',na=False)]
        dist.append(h.groupby('CDR3aa')['#count'].sum())
    counts=pd.concat(dist,axis=1).fillna(0).to_numpy().T
    assert counts.min()>=0 and counts.sum(1).min()>0
    cdf=counts.cumsum(1)/counts.sum(1)[:,None]
    for factor in [1,4,10]:
        full=[];observed=[]
        eligible=np.array([((np.delete(counts,i,axis=0)>0).sum(0)>=2).sum() for i in range(9)])
        for _ in range(1000):
            order=rng.permutation(9)
            full.append(eligible[order[-1]])
            seen=set();shared=set()
            for i,n in zip(order,depth):
                seq=set(np.searchsorted(cdf[i],rng.random(n*factor),side='right'))
                shared.update(seq&seen)
                seen.update(seq)
            observed.append(len(shared))
        assert np.all(np.array(full)>=observed)
        benchmark.append([group,factor,np.median(full),np.mean(observed),np.mean(np.array(observed)==0)])
save('benchmark',pd.DataFrame(benchmark,columns='group multiplier median_full_shared mean_recovered prob_zero'.split()))
