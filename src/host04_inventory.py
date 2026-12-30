import gzip,csv,re,pandas as pd
from pathlib import Path
out=Path('outputs/host04')
rows=[]
for f in sorted(Path('data/raw/m3_omics/geo').glob('*series_matrix*.gz')):
 fields=[];n=0;age=[];cor=[];platform=''
 for line in gzip.open(f,'rt',errors='replace'):
  if line.startswith('!series_matrix_table_begin'):break
  if not line.startswith('!Sample_'):continue
  key,*v=next(csv.reader([line],delimiter='\t'))
  n=max(n,len(v))
  if key=='!Sample_platform_id':platform=','.join(sorted(set(v)))
  if 'characteristics' in key:
   fields.extend(sorted(set(s.split(':')[0][:50] for s in v if ':' in s)))
  if any(re.search(r'\bage\b|age_month|age at',s,re.I) for s in v):age.append(key)
  if any(re.search(r'coronary|aneurysm|\bCAA\b|\bCALs?\b|dilated|z.score',s,re.I) for s in v):cor.append(key)
 rows.append([f.name.split('_')[0],platform,n,bool(age),bool(cor),'|'.join(fields)[:500]])
d=pd.DataFrame(rows,columns='series platform samples age_hint coronary_hint fields'.split())
d.to_csv(out/'inventory.csv',index=False)
print(len(d));print(d[d.coronary_hint].to_string(index=False,max_colwidth=65))
