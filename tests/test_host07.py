import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from host07_compare import align,leads

def test_match():
    j=pd.DataFrame(dict(RSID=['rs1','rs2','rs3','rs4'],chrom=[1]*4,POS=[1,2,3,4],REF=['A']*4,ALT=['G','T','G','G'],BETA=[1]*4))
    e=pd.DataFrame(dict(snp=j.RSID,chrom=j.chrom,pos=[1,2,4,4],effect_allele=['A','T','G','T'],other_allele=['G','A','A','C'],beta=[-1]*4))
    d=align(j,e)
    assert list(d.agree)==[1,-1] and list(d.pal)==[False,True]
    assert list(align(j,pd.concat([e,e.iloc[:1]])).RSID)==['rs2']

def test_clump():
    d=pd.DataFrame(dict(chrom=[1,1,1,2],POS=[2,1,1000002,2],P=[.02,.01,.03,.04]))
    assert leads(d,'P',1000000).index.tolist()==[1,2,3]
