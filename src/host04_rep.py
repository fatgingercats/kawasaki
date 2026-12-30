from host04_lib import *
d=pd.read_csv('outputs/tables/m5_pilot_sample_manifest.csv')
records=[]
for r in d[d.cohort=='SRP594059'].itertuples():
 t=pd.read_csv(Path('data/processed/m5_pilot/bcr')/r.run_accession/(r.run_accession+'_report.tsv'),sep='\t')
 t=t[t.CDR3aa.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',na=False)]
 for chain in ['IGH','TRB']:
  s=t[t.V.str.startswith(chain,na=False)]
  c=s.groupby('CDR3aa')['#count'].sum()
  n=c.sum()
  if n<2:continue
  row=dict(group=r.group,run=r.run_accession,chain=chain,reads=n,types=len(c),top=c.max()/n,pair=(c*(c-1)).sum()/(n*(n-1)),length=np.average(c.index.str.len(),weights=c))
  if chain=='IGH':
   for iso in ['IGHA','IGHG','IGHM']:row[iso]=s.loc[s.C.str.startswith(iso,na=False),'#count'].sum()/n
  records.append(row)
z=pd.DataFrame(records);z.to_csv(out/'rep_profiles.csv',index=False)
rows=[]
for chain,m in z.groupby('chain'):
 for g in ['KD','KDCAL']:
  ref='NC' if g=='KD' else 'KD'
  b=m[m.group.isin([g,ref])].sort_values('group',key=lambda s:s!=g)
  n=sum(b.group==g)
  indices=np.array(list(combinations(range(len(b)),n)))
  for col in ['top','pair','length','IGHA','IGHG','IGHM']:
   a=b[col].values
   if np.isnan(a).any():continue
   v=stats.rankdata(a)[indices].sum(axis=1)-n*(len(a)+1)/2
   rows.append([chain,g,ref,col,np.median(a[:n]),np.median(a[n:]),np.mean(abs(v)>=abs(v[0]))])
r=pd.DataFrame(rows,columns='chain label ref metric median baseline p'.split())
r['q']=multipletests(r.p,method='fdr_bh')[1]
r.to_csv(out/'rep_tests.csv',index=False);print(r.nsmallest(6,'p'))
