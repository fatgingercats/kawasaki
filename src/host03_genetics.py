import pandas as pd,numpy as np
from statsmodels.stats.multitest import multipletests
b=pd.read_csv('data/raw/m2_gwas/files/GCST90014243.h.tsv.gz',sep='\t',usecols=['variant_id','effect_allele','other_allele','p_value','odds_ratio','hm_rsid'])
b=b.dropna(subset=['variant_id','p_value','odds_ratio']).drop_duplicates('variant_id',keep=False).set_index('variant_id')
print(len(b),b.hm_rsid.notna().sum())
print(b.loc[b.index.isin('rs1801274 rs28493229 rs2254546 rs4813003 rs2857151 rs2233152'.split())])
hits=[]
for a in pd.read_csv('data/processed/m2_gwas/kd_gcst90013537_usable_snps.csv',chunksize=150000,usecols=['snp','chrom','pos','effect_allele','other_allele','beta','pval']):
 hits.append(a[a.snp.isin(b.index)])
x=pd.concat(hits).drop_duplicates('snp',keep=False).set_index('snp').join(b,rsuffix='_2')
ok=(x.effect_allele==x.effect_allele_2)&(x.other_allele==x.other_allele_2)
rev=(x.effect_allele==x.other_allele_2)&(x.other_allele==x.effect_allele_2)
x['aligned_OR']=np.where(ok,x.odds_ratio,1/x.odds_ratio)
x=x[(ok|rev)&(x.effect_allele+x.other_allele).isin(['AC','CA','AG','GA','TC','CT','GT','TG'])].sort_values('pval')
print('matched',len(x))
sel=[]
for row in x[x.pval<1e-4].itertuples():
 if all(r.chrom!=row.chrom or abs(r.pos-row.pos)>1e6 for r in sel):sel.append(row)
y=x.loc[[r.Index for r in sel]].copy()
y['same']=np.sign(y.beta)==np.sign(np.log(y.aligned_OR))
if len(y):y['q']=multipletests(y.p_value,method='fdr_bh')[1]
print(y[['chrom','pos','pval','p_value','same']].head(10))
y.to_csv('outputs/host03/replication.csv')
from scipy.stats import binomtest
print('direction',binomtest(int(y.same.sum()),len(y)),y.q.min())
