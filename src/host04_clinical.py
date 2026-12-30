from host04_lib import *
def keyed(i):
 rows={}
 for r in csv.reader(gzip.open(raw/f'geo/GSE{i}_series_matrix.txt.gz','rt'),delimiter='\t'):
  if not r:continue
  if r[0]=='!series_matrix_table_begin':break
  if r[0]=='!Sample_title':titles=r[1:]
  if r[0]=='!Sample_characteristics_ch1':rows[r[1].split(': ')[0]]=[s.split(': ',1)[1] for s in r[1:]]
 return pd.DataFrame(rows,index=titles)
a=keyed(63881).join(keyed(73463)[['gender']])
print(pd.crosstab(a.Sex,a.gender))
a=a[a.phase=='Acute'].copy()
a['yr']=np.log2(a.age_month.astype(float))
a['day']=a.doi.astype(float)
a['sexcode']=a.Sex.astype(float)
a['young']=a.age_month.astype(float)<12
print(a.groupby('aneurysm')[['yr','day','sexcode']].median(),pd.crosstab(a.young,a.aneurysm))
rows=[]
for end in ['CAL','CAA','dilation']:
 d=a.copy()
 if end=='CAA':d=d[d.aneurysm!='Dilated'].copy()
 if end=='dilation':d=d[d.aneurysm!='Aneurysm'].copy()
 d['event']=(d.aneurysm!='Normal').astype(int)
 for group,b in [('all',d),('matched',d.dropna(subset=['gender'])),('restricted',d[d.phenotype!='OFI'])]:
  fit=sm.logit('event ~ yr + day + sexcode',b).fit(disp=0)
  for term in ['yr','day','sexcode']:rows.append([end,group,len(b),term,np.exp(fit.params[term]),*np.exp(fit.conf_int().loc[term]),fit.pvalues[term]])
d=pd.DataFrame(rows,columns='outcome subset n term OR low high p'.split())
d['q']=multipletests(d.p,method='fdr_bh')[1]
print(d[d.subset=='all']);d.to_csv(out/'clinical.csv',index=False)
a['months']=a.age_month.astype(float)
a['band']=pd.cut(a.months,[-1,5.99999,11.99999,59.99999,119.99999,1e5],labels=['0-5','6-11','12-59','60-119','120+'])
ct=pd.crosstab(a.band,a.aneurysm);ct.to_csv(out/'agebands.csv');print(ct)
res=[]
for mask in ['all','matched','by7','matched_by7']:
 t=a.copy()
 if 'matched' in mask:t=t.dropna(subset=['gender'])
 if 'by7' in mask:t=t[t.day<=7]
 for lim in [6,12]:
  for label in ['CAA','CAL']:
   s=t[(t.months<lim)|(t.band=='12-59')]
   cases=s.aneurysm=='Aneurysm' if label=='CAA' else s.aneurysm!='Normal'
   exposed=s.months<lim
   tab=np.array([[sum(exposed&cases),sum(exposed&~cases)],[sum(~exposed&cases),sum(~exposed&~cases)]])
   res.append([mask,lim,label,*tab.flatten(),stats.fisher_exact(tab).pvalue])
d=pd.DataFrame(res,columns='group months endpoint young_yes young_no ref_yes ref_no p'.split())
d['q']=multipletests(d.p,method='fdr_bh')[1];d.to_csv(out/'agecheck.csv',index=False)
