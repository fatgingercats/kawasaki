from host04_lib import *
m=matrix(63881)
e=m.iloc[:,list(m.columns).index('tissue')+1:].apply(pd.to_numeric)
m.index=e.index=m.patient_id.str.replace('[AC]$','',regex=True)
mask=m.phase=='Acute'
x=m[mask].copy()
z=(e-e.mean())/e.std()
gl=next(l.strip().split('\t')[2:] for l in open(raw/'reactome/ReactomePathways.gmt') if 'R-HSA-210991\t' in l)
gl=sorted(set(gl)&set(z.columns))
x['age']=np.log1p(x.age_month.astype(float))
x['day']=x.doi.astype(float)
x['cal']=(x.aneurysm!='Normal').astype(int)
x['aneur']=(x.aneurysm=='Aneurysm').astype(int)
for name,g in dict(B='CD79A CD19 MS4A1',T='CD3D CD3E CD2',mono='CD14 LYZ AIF1',neut='S100A8 FCGR3B CEACAM8',plate='PF4 PPBP GP9').items():
 x[name]=z[mask.values][g.split()].mean(axis=1)
rows=[]
for label,arr in [('acute',z[mask.values]),('recovery',z[~mask.values]),('diff',z[mask.values]-z[~mask.values])]:
 for g in gl+['mean']+['omit_'+g for g in gl]:
  val=arr[g] if g in gl else arr[[k for k in gl if 'omit_'+k!=g]].mean(axis=1)
  b=x.assign(value=val)
  for tag,sub,cov in [('base',b,''),('adjust',b,'+B+T+mono+neut+plate'),('restricted',b[b.phenotype!='OFI'],''),('aneur',b[b.aneurysm!='Dilated'],'')]:
   if g.startswith('omit') and tag!='base':continue
   fit=sm.ols('value ~ cal+age+C(Sex)+day'+cov,sub).fit(cov_type='HC3')
   rows.append([label,g,tag,fit.nobs,fit.params.cal,fit.pvalues.cal])
d=pd.DataFrame(rows,columns='time gene model n beta p'.split())
d.to_csv(out/'basigin.csv',index=False)
print(d[d.gene.isin(['BSG','mean'])].round(5))
print(d[(d.time=='acute')&(d.model=='base')&~d.gene.str.startswith('omit')].nsmallest(6,'p'))
