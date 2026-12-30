"""Descriptive contrasts only. Run from repository root."""
import pandas as pd
from pathlib import Path
o=Path('outputs/host34')
o.mkdir(exist_ok=True)
d=pd.read_csv(next(Path('outputs/host29_coronary_vs_valve').glob('*.csv'))).set_index(['atlas','niche','age_bin'])
d=d.filter(regex='_pct$').T.sort_index(axis=1)
def pair(a,n):
    t=d[a,n]
    return t.Infant_Child,t.Adult
v,w=pair('hill2022_infant','Vascular_EC')
e,f=pair('hill2022_infant','Endocardial_Valve_EC')
g,h=pair('sim2021_matur','Vascular_EC')
r=pd.DataFrame(dict(child_gap=v-e,adult_gap=w-f,age_interaction=(v-e)-(w-f),hill_age=v-w,sim_age=g-h))
r['agreement']=(r.hill_age>0)&(r.sim_age>0)&(r.child_gap>0)&(r.age_interaction>0)
r.round(3).to_csv(o/'endothelial.csv')
print(r[r.agreement],len(r))
x,y=pair('hill2022_infant','VSMC')
u,t=pair('sim2021_matur','VSMC')
s=pd.DataFrame(dict(hill_age=x-y,sim_age=u-t))
s.round(3).to_csv(o/'smooth_muscle.csv')
print(s[(s.hill_age>0)&(s.sim_age>0)])
