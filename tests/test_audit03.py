import pandas as pd
from pathlib import Path
out=Path('outputs/audit03')
def test_annual():
    a=pd.read_csv(out/'annual.csv')
    assert len(a)==60 and not a.duplicated(['age','year']).any()
    assert a.groupby('year').cases_total.sum().loc[[2019,2020]].tolist()==[15180,9798]
def test_cross_country():
    a=pd.read_csv(out/'international.csv')
    assert len(a)==6 and (a.change0>a.change14).all()
def test_models():
    a=pd.read_csv(out/'model.csv')
    assert len(a)==24 and a.groupby('baseline').size().eq(6).all()
    assert a.loc[a.groupby('baseline').pooled.idxmin()].model.nunique()>1
def test_measures():
    a=pd.read_csv(out/'external.csv')
    assert len(a)==12 and a.adjusted_p_BH.between(0,1).all()
    b=pd.read_csv(out/'split.csv')
    assert len(b)==9 and b.p_zero.between(0,1).all()
