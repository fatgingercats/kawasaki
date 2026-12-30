"""Run from repository root. No reconstructed individual outcomes."""
from pathlib import Path
import pandas as pd
import re
o=Path('outputs/host35')
o.mkdir(exist_ok=True)
h=pd.read_csv('outputs/host04/history.csv').set_index(['wave','phase','endpoint'])
lines=Path('data/processed/m2_pdf_full/2023_24.txt').read_text().split('\n')
def vals(i):
 s=re.sub(r'\([^)]*\)','',lines[i-1].replace(',','')).split('歳')[-1].replace('以上','')
 return list(map(int,re.findall(r'\b[0-9]+\b',s)))
rows=[]; tests=[]
for w in [26,27,28]:
 d={}
 for phase,start in [('presentation',1980),('acute',2047),('month',2109)]:
  if w==28:
   a,b,c=[vals(i) for i in range(start,start+3)]
   for t in [a,b,c]:assert sum(t[1:5])==t[5]
   z=[i+j for i,j in zip(b,c)]
   for k,i in [('small',1),('medium',2),('giant',3)]:
    d[phase,k]=(a[i],z[i])
   d[phase,'medium_plus']=(a[2]+a[3],z[2]+z[3])
   d[phase,'N']=(a[0],z[0])
  else:
   for k in ['small','medium','giant','medium_plus']:
    r=h.loc[w,phase,k]
    d[phase,k]=(int(r.younger_cases),int(r.older_cases))
   d[phase,'N']=(int(r.younger_total),int(r.older_total))
 for k in ['small','medium','giant','medium_plus']:
  a,b=d['acute',k];c,e=d['month',k]
  rows.append(dict(wave=w,grade=k,acute_y=a,acute_ref=b,month_y=c,month_ref=e,ratio_y=c/a,ratio_ref=e/b,relative=c*b/(a*e)))
 # Same fractions by acute grade in both age groups leading to month small.
 # Reserve at least the reference group's month medium+ in its acute medium+ pool.
 # Relax all other constraints. Allocate reference cases to highest young/ref ratio first.
 s=d['month','small'][1]; cap=d['acute','medium_plus'][1]-d['month','medium_plus'][1]
 v=0
 for slope,n,k in sorted([(d['acute',k][0]/d['acute',k][1],d['acute',k][1],k) for k in ['small','medium','giant']],reverse=True):
  take=min(s,n,cap if k!='small' else s)
  v+=take*slope;s-=take
  if k!='small':cap-=take
 assert s==0
 y=d['month','small'][0]
 tests.append(dict(wave=w,observed=y,relaxed_ceiling=v,gap=y-v))
for name,data in [('phases',rows),('mix',tests)]:
 df=pd.DataFrame(data);print(df.round(3).to_string(index=False));df.to_csv(o/(name+'.csv'),index=False)
# Drop the reservation assumption, even allowing EVERY larger case to enter small.
free=[]
for w in [26,27,28]:
 r=[x for x in rows if x['wave']==w][:3]
 s=r[0]['month_ref'];v=0
 for x in sorted(r,key=lambda x:x['acute_y']/x['acute_ref'],reverse=True):
  m=min(s,x['acute_ref']);s-=m;v+=m*x['acute_y']/x['acute_ref']
 free.append([w,r[0]['month_y'],v,r[0]['month_y']-v])
print(free)
pd.DataFrame(free,columns=['wave','observed','max_no_reserve','gap']).to_csv(o/'stress.csv',index=False)
age=[]
for i,label in enumerate(['<1','1-2','3-4','5-9','10+']):
 a,b=vals(2047+i),vals(2109+i)
 age.append([label,a[1],b[1],b[1]/a[1],(b[1]/b[0])/(a[1]/a[0])])
pd.DataFrame(age,columns=['years','acute_small','month_small','count_ratio','prevalence_ratio']).to_csv(o/'age.csv',index=False)
