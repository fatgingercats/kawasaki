from pathlib import Path
import pandas as pd
import numpy as np
from xml.etree import ElementTree
p=Path('outputs/host06')
def test_regions():
 d=pd.read_csv(p/'regions.csv')
 assert list(d.year)==list(range(2003,2025))
 assert (d.Okinawa<d.Kinki6).all() and (d.Okinawa<d.Kinki7).all()
 assert np.isclose(d.Okinawa.mean()/d.Kinki6.mean(),.5841504248)
 w=pd.read_csv(p/'within.csv')
 assert (w.assignments==525).all() and w.iloc[0].descriptive_p>.4
 assert len(ElementTree.parse(p/'regions.svg').findall('{http://www.w3.org/2000/svg}polyline'))==3
def test_donor():
 d=pd.read_csv(p/'donor.csv')
 e=d.query("gene=='ELN' and reference=='endocardial cell'").set_index('subset')
 assert e.loc['all','permutations']==330 and e.loc['CHD','permutations']==70
 assert e.loc['all','loo_low']>3 and e.loc['CHD','holm6']>.1
 x=pd.read_csv(p/'pathways.csv')
 a=x[x.feature.str.startswith('R-HSA-1566948')&~x.omit3].set_index('atlas')
 assert a.loc['hill2022','p']>.8 and a.loc['fetal_adult_normal','maxT']<.05
def test_pairs_and_gwas():
 a=pd.read_csv(p/'paired.csv')
 assert len(a)==6 and sum(a.change>10)==3
 b=pd.read_csv('outputs/host05/gwas.csv')
 assert len(b)==24 and b.holm.min()>.7
