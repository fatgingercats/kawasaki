from pathlib import Path
import pandas as pd
import numpy as np
tab=Path('outputs/tables')
out=Path('outputs/audit02')
a=pd.read_csv(tab/'m4_age_incidence_2019_2024_complete.csv').pivot(index='age_group',columns='year',values='incidence_total').loc[[str(i)+'歳' for i in range(5)]]
series=pd.read_csv(tab/'m4_japan_annual_kd_series.csv').set_index('year').incidence_0_4_per_100k
rows=[]
for year in [2019,2020]:
    for trend in [-.05,-.03,0,.03,.05]:
        obs=np.array([a.iloc[i][year+i] for i in range(5)])
        expected=a[2019].values*(1+trend)**(year+np.arange(5)-2019)
        delta=obs-expected
        rows.append([year,trend,obs.sum(),expected.sum(),obs.sum()/expected.sum(),delta[:3].sum(),delta[3:].sum()])
d=pd.DataFrame(rows,columns='index_year assumed_trend observed expected ratio early_delta late_delta'.split())
print(d.round(3))
d.to_csv(out/'age_sensitivity.csv',index=False)
print(series.loc[2015:2019])
for y in [2023,2024]:
    print(y,(a[y]/a[2019]).round(3).tolist())
