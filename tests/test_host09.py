from pathlib import Path
import sys
import pandas as pd
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from host09_shared import blocks

def test_regions_and_sign():
    x=pd.DataFrame(dict(pos=[100,40000000,70000000],bj=[1,-1,-1],be=[1,1,-1],pj=[.1,.01,.2],pe=[.1,.01,.2],zp=[np.nan,1,1],r2=[.98,.99,.82],af=[.4,.2,.2]))
    d=blocks(x,19).query('width==2')
    assert 'dropchr' not in d.tag.values
    assert d.query('tag=="all"').sign.sum()==1
    assert d.query('tag=="outside"').sign.sum()==2
    assert d.query('tag=="strict"').n.sum()==1
    assert d.query('tag=="poland"').sign.sum()==-1

def test_even_block_weights():
    x=pd.DataFrame(dict(pos=[1,2,3000001],bj=[1,1,-1],be=[1,1,1],pj=.1,pe=.1,zp=np.nan,r2=.99,af=.2))
    d=blocks(x,2).query('width==2 and tag=="all"')
    assert d.sign.mean()==0 and d.n.sum()==3
