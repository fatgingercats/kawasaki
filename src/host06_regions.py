from pathlib import Path
import pandas as pd,numpy as np
out=Path('outputs/host06')
d=pd.read_csv('outputs/host04/long.csv')
p=d.pivot(index='year',columns='prefecture_code',values='incidence_0_4_per_100k')
assert p.shape==(22,47) and p.notna().all().all()
# Geographic contrasts only. Hokkaido deliberately excluded. Never infer ethnicity.
groups={'Okinawa':[47],'Kinki6':[25,26,27,28,29,30],'Kinki7':list(range(24,31)),'Tohoku':list(range(2,8)),'Kanto':list(range(8,15)),'Shikoku':list(range(36,40)),'six_high_JAS':[2,3,5,7,32,46],'other_mainland':[i for i in range(2,47) if i not in [2,3,5,7,32,46]],'mainland':list(range(2,47))}
g=pd.DataFrame({k:p[v].mean(axis=1) for k,v in groups.items()})
g['Okinawa_rank_low_first']=p.drop(columns=1).rank(axis=1)[47]
g.to_csv(out/'regions.csv')
rows=[]
for left,right in [('Okinawa','Kinki6'),('Okinawa','Kinki7'),('Okinawa','mainland'),('Tohoku','Kinki6'),('six_high_JAS','other_mainland')]:
 for l,h in [(2003,2024),(2003,2010),(2011,2019),(2020,2022),(2023,2024)]:
  a=g.loc[l:h,left];b=g.loc[l:h,right]
  rows.append([left,right,l,h,a.mean(),b.mean(),a.mean()/b.mean(),sum(a>b),len(a)])
r=pd.DataFrame(rows,columns='left right start end mean1 mean2 ratio years_above years'.split())
r.to_csv(out/'ratios.csv',index=False);print(r.round(3).to_string(index=False))
print('Okinawa rank',g.iloc[:,-1].describe())
# Report each highlighted prefecture separately and assess sensitivity to any one.
ids=groups['six_high_JAS'];b=g.other_mainland.mean()
z=pd.DataFrame({'code':ids,'mean':[p[i].mean() for i in ids],'drop_ratio':[p[[j for j in ids if j!=i]].mean().mean()/b for i in ids]})
z.to_csv(out/'leave_region.csv',index=False);print(z)
