from host04_lib import paths,pd,np,Path,combinations
from statsmodels.stats.multitest import multipletests
dest=Path('outputs/host06')
f=Path('outputs/m6_heart')
rows=[]
for name,target,ref,young in [('hill2022','vascular associated smooth muscle cell','endocardial cell','infant_<1y'),('fetal_adult_normal','VSMC','endocardial_EC','developing_normal')]:
 m=pd.read_csv(f/(name+'_meta.csv')).set_index('_grp')
 x=pd.read_csv(f/(name+'_pseudobulk.csv.gz'),index_col=0).T
 ids=[i for i in m.donor_id.unique() if i+'|'+target in x.index and i+'|'+ref in x.index]
 y=m.loc[[i+'|'+target for i in ids],'age_bin'].eq(young).values
 X=x.loc[[i+'|'+target for i in ids]].reset_index(drop=True)-x.loc[[i+'|'+ref for i in ids]].reset_index(drop=True)
 W=np.array([np.isin(np.arange(len(y)),j) for j in combinations(range(len(y)),y.sum())])
 W=W/y.sum()-(~W)/(~y).sum()
 v=y/y.sum()-(~y)/(~y).sum()
 for remove in [False,True]:
  S=paths(X.drop(columns=['ELN','FBLN5','EFEMP1'],errors='ignore') if remove else X)
  Z=(S-S.mean())/S.std()
  assert np.isfinite(Z.values).all()
  obs=v@Z.values
  null=np.abs(W@Z.values)
  p=(null>=abs(obs)-1e-9).mean(0)
  maxp=(null.max(1)[:,None]>=abs(obs)-1e-9).mean(0)
  a=pd.DataFrame(dict(atlas=name,omit3=remove,feature=S.columns,delta=obs,p=p,holm=multipletests(p,method='holm')[1],maxT=maxp))
  rows.append(a)
df=pd.concat(rows);df.to_csv(dest/'pathways.csv',index=False)
print(df[df.feature.str.contains('Elastic fibre formation|Molecules associated with elastic fibres|R-HSA-5173105 ')].round(4).to_string(index=False))
print(df[df.maxT<.05].groupby(['atlas','omit3']).size())
