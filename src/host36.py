from pathlib import Path
import pandas as pd,numpy as np,itertools
from scipy.stats import spearmanr
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
P=Path('outputs/m6_heart');O=Path('outputs/host36')
m=pd.read_csv(P/'gse64486_clinical_meta.csv')
x=pd.read_csv('data/raw/m3_omics/geo/GSE64486_GSE64486_expression_broad.txt.gz',sep='\t').groupby('Gene.Symbol')[m.col.tolist()].mean().T
assert m.title.str.startswith('KD').tolist()==[True]*8+[False]*7
z=((x-x.mean())/x.std()).dropna(axis=1)
L=z[z.columns.intersection('PTPRC CD14 CD68 CSF1R CD3D CD3E MS4A1 MZB1 JCHAIN S100A8 S100A9 ITGAM'.split())].mean(axis=1).values
V=z[z.columns.intersection('MYH11 TAGLN CNN1 ACTA2 DES MYOCD LMOD1'.split())].mean(axis=1).values
D=np.r_[np.ones(8),np.zeros(7)]
B=pd.get_dummies(m.col.str.split('X').str[1],drop_first=True,dtype=float).values
M=np.zeros((6435,15));M[np.arange(6435)[:,None],list(itertools.combinations(range(15),8))]=1
rows=[];gs=[];scores={}
def test(name,y):
 y=np.asarray(y);perm=(M/8-(1-M)/7)@y
 out=[name,perm[0],np.mean(abs(perm)>=abs(perm[0])-1e-10)]
 for cov in [L,V,B,np.c_[L,V]]:
  fit=sm.OLS(y,np.column_stack((np.ones(15),D,cov))).fit(cov_type='HC3',use_t=True)
  out.extend([fit.params[1],fit.pvalues[1]])
 out.extend([y[:4].mean()-y[8:].mean(),y[4:8].mean()-y[8:].mean()])
 rows.append(out);scores[name]=y
A={}
for name,sc,ec,age in [('hill2022','vascular associated smooth muscle cell','arterial_EC_sub','infant'),('fetal_adult_normal','VSMC','arterial_EC','developing'),('sim2021_normal','smooth muscle cell','endothelial cell','fetal')]:
 meta=pd.read_csv(P/(name+'_meta.csv')).rename(columns={'cell_type':'comp'})
 pb=pd.read_csv(P/(name+'_pseudobulk.csv.gz'),index_col=0)
 def mat(c):
  a=meta[meta.comp==c]
  return pb[a._grp].set_axis(a.donor_id,axis=1)
 s,e=mat(sc),mat(ec)
 bins=meta[meta.comp==sc].set_index('donor_id').age_bin
 for kind,t in [('smc',s),('ec',e[s.columns]),('contrast',s-e[s.columns])]:
  for tag in ([age,'child'] if name.startswith('sim') else [age]):
   young=bins.str.startswith(tag);old=bins.str.startswith('adult') if name.startswith('sim') else ~young
   eff=t.loc[:,young].mean(axis=1)-t.loc[:,old].mean(axis=1)
   A.setdefault(kind,{})[name+tag]=eff
for kind,parts in A.items():
 a=pd.DataFrame(parts).dropna();a=a.loc[a.index.intersection(z.columns)]
 a.columns=['hill','normal','fetal','child']
 # select using only the first two atlases
 for n in [50,100,200]:
  vec=[];name=kind+str(n)
  for sign in [1,-1]:
   b=a[(sign*a.hill>0)&(sign*a.normal>0)]
   genes=(b[['hill','normal']]*sign).rank(pct=True).min(axis=1).nlargest(n).index
   assert len(genes)==n
   vec.append(z[genes].mean(axis=1))
   gs.append(a.loc[genes].assign(name=name,sign=sign))
  test(name,vec[0]-vec[1])
 for col in ['fetal','child']:
  genes=pd.concat(gs[-4:-2])
  print(kind,col,(genes[col]*genes.sign>0).sum(),round((genes[col]*genes.sign).mean(),3))
for gene in 'PRRX1 TGFBR2 SKIL STAT1 MEOX1 SOX17 ELN TGFB1 PDGFA FGF2 VEGFA'.split():
 if gene in z:test(gene,z[gene])
test('contractile',V)
r=pd.DataFrame(rows,columns='name diff p leuk pl smc ps batch pb both p2 untreated treated'.split())
r['q']=multipletests(r.p,method='fdr_bh')[1]
r.to_csv(O/'tests.csv',index=False);pd.concat(gs).to_csv(O/'genes.csv')
m.assign(**scores).to_csv(O/'scores.csv',index=False)
print(r[['name','diff','p','leuk','smc','batch','both','q']].round(3).to_string(index=False))
# Additional sensitivity: independent ranking within each coronary specimen
rank=x.rank(axis=1,pct=True)
out=[]
for key in ['smc100','ec100','contrast100']:
 g=pd.concat(gs);g=g[g.name==key]
 t=rank[g.index[g.sign==1]].mean(axis=1)-rank[g.index[g.sign==-1]].mean(axis=1)
 test(key+'_rank',t)
for key,y in scores.items():
 vals=[]
 for i in range(15):
  mask=np.arange(15)!=i
  vals.append(y[mask&(D==1)].mean()-y[mask&(D==0)].mean())
 out.append([key,y[:8].mean()-y[8:].mean(),min(vals),max(vals),spearmanr(y,L).statistic])
df=pd.DataFrame(out,columns=['key','diff','loo_min','loo_max','rho_leuk'])
df.to_csv(O/'sensitivity.csv',index=False)
print(df[df.key.isin(['FGF2','PRRX1','smc100','STAT1','SKIL'])|df.key.str.endswith('rank')].round(4))
# age contrasts for candidate genes on the donor scale
allgenes=['PRRX1','STAT1','TGFBR2','SKIL','FGF2','ELN','MEOX1','TGFB1','SOX17']
cand=pd.DataFrame(A['smc']).reindex(allgenes)
cand['KD_raw_log']=x.iloc[:8].mean()-x.iloc[8:].mean()
cand.to_csv(O/'candidates.csv')
print(cand.round(2))
loc=[]
for k in ['hill2022','sim2021_normal','fetal_adult_normal']:
 p=pd.read_csv(P/(k+'_pseudobulk.csv.gz'),index_col=0).loc['PRRX1']
 meta=pd.read_csv(P/(k+'_meta.csv')).rename(columns={'cell_type':'comp'})
 meta['expr']=meta._grp.map(p)
 for (ct,bin),b in meta.groupby(['comp','age_bin']):
  loc.append([k,ct,bin,len(b),b.expr.mean(),b.expr.median()])
pd.DataFrame(loc,columns=['atlas','cell','age','n','mean','median']).to_csv(O/'prrx1.csv',index=False)
paired=[]
for k in ['hill2022','sim2021_normal']:
 d=pd.read_csv(P/(k+'_meta.csv')).rename(columns={'cell_type':'comp'})
 d['expr']=d._grp.map(pd.read_csv(P/(k+'_pseudobulk.csv.gz'),index_col=0).loc['PRRX1'])
 a=d.pivot(index=['donor_id','age_bin'],columns='comp',values='expr')
 diff=(a.filter(like='smooth muscle').iloc[:,0]-a.filter(like='fibroblast').iloc[:,0]).dropna()
 for y0,y1 in ([('infant_<1y','child_3_17y')] if k=='hill2022' else [('child_4_14y','adult'),('fetal','adult')]):
  v=diff.xs(y0,level=1);w=diff.xs(y1,level=1);arr=np.r_[v,w]
  stat=v.mean()-w.mean()
  null=[(arr[list(c)].mean()-arr.mean())*len(arr)/len(w) for c in itertools.combinations(range(len(arr)),len(v))]
  paired.append([k,y0,y1,len(v),len(w),stat,np.mean(np.abs(null)>=abs(stat)-1e-9)])
pd.DataFrame(paired,columns=['atlas','young','ref','n_y','n_ref','diff','p']).to_csv(O/'paired.csv',index=False)
