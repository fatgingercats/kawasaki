from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
out=Path('outputs/host05')
b=pd.read_csv('data/raw/m2_gwas/files/GCST90014243.h.tsv.gz',sep='\t',usecols='hm_rsid hm_chrom hm_pos hm_effect_allele hm_other_allele hm_odds_ratio p_value hm_effect_allele_frequency'.split()).dropna().drop_duplicates('hm_rsid',keep=False).set_index('hm_rsid')
items=[]
for x in pd.read_csv('data/processed/m2_gwas/kd_gcst90013537_usable_snps.csv',chunksize=125000):
 items.append(x.loc[x.snp.isin(b.index)])
d=pd.concat(items).drop_duplicates('snp',keep=False).set_index('snp').join(b)
ea,oa=d.effect_allele,d.other_allele
same=(ea==d.hm_effect_allele)&(oa==d.hm_other_allele)
rev=(ea==d.hm_other_allele)&(oa==d.hm_effect_allele)
coord=(d.chrom==d.hm_chrom)&(d.pos==d.hm_pos)
print(len(d),coord.sum(),same.sum(),rev.sum())
d['zb']=np.sign(np.log(d.hm_odds_ratio))*norm.isf(d.p_value/2)*np.where(same,1,-1)
d['za']=np.sign(d.beta)*norm.isf(d.pval/2)
d['maf']=np.minimum(d.hm_effect_allele_frequency,1-d.hm_effect_allele_frequency)
d=d[coord&(same|rev)&(ea+oa).isin('AG GA AC CA TC CT TG GT'.split())&d.chrom.between(1,22)&(d.hm_odds_ratio>0)&np.isfinite(d.za)&np.isfinite(d.zb)].copy()
print('aligned',len(d),'median z discrepancy',np.median(abs(d.za-d.beta/d.se)))
assert len(d)>50000
d['known']=((d.chrom==6)&d.pos.between(24e6,36e6))|((d.chrom==1)&d.pos.between(159e6,164e6))|((d.chrom==19)&d.pos.between(38e6,43e6))|((d.chrom==8)&d.pos.between(9e6,14e6))|((d.chrom==20)&d.pos.between(43e6,48e6))|((d.chrom==4)&d.pos.between(182e6,188e6))
d['block']=(d.pos//2e6).astype(int)
d.to_csv(out/'harmonized.csv.gz',compression={'method':'gzip','compresslevel':1,'mtime':0})
rng=np.random.default_rng(29518)
flips=rng.choice([-1.,1.],size=(50000,22))
rows=[]
for name,x in [('all',d),('common',d[d.maf>=.05]),('outside',d[(d.maf>=.05)&~d.known])]:
 for col,test in [('za','zb'),('zb','za')]:
  y=x.loc[x[col].abs().sort_values(ascending=False).index].drop_duplicates(['chrom','block'])
  for p in [1,.01,.001,.0001]:
   g=y[norm.sf(y[col].abs())*2<=p].copy()
   z=np.sign(g[col])*g[test]
   sums=z.groupby(g.chrom).sum().reindex(range(1,23),fill_value=0).values
   prob=(1+sum(abs(flips@sums)>=abs(sums.sum())-1e-10))/(1+len(flips))
   rows.append([name,col,p,len(g),sum(z>0),z.mean(),sums.sum()-sums.max(),prob])
r=pd.DataFrame(rows,columns='set discovery threshold blocks agree mean_signed_z sum_drop_best_chr p'.split())
r['holm']=multipletests(r.p,method='holm')[1]
r.to_csv(out/'gwas.csv',index=False);print(r.round(5).to_string(index=False))
