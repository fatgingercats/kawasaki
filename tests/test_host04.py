from pathlib import Path
import pandas as pd
import numpy as np

root=Path(__file__).resolve().parents[1]/'outputs/host04'
def read(name):
    return pd.read_csv(root/(name+'.csv'))

def test_rates_and_joint_bounds():
    j=read('japan_outcomes')
    a=j.query("phase=='acute' and endpoint=='all'")
    assert a.n.sum()==29603 and a.cases.sum()==2088
    assert (a.cases<=a.n).all()
    b=read('joint')
    assert len(b)==45 and (b.lower_rate>=0).all() and (b.upper_ref<=1).all()
    r=b.query("phase=='acute' and endpoint=='any'").set_index('subset').lower_RR
    crude=(589-133-122)/(4934-133-122)/((1135+164-167)/(19803-895-190))
    assert 1<crude<=r.both<1.19
    assert r.early_typical<1<r.typical
    assert np.isclose(r['all'],589/4934/(1299/19803))

def test_historical_contrast():
    d=read('contrast')
    assert len(d)==21 and (d.floor<=d.ratio_detected).all()
    a=d.query("phase=='acute' and coronary=='small'")
    assert list(a.wave)==[26,27,28]
    assert np.allclose(a.floor,[857*268/(709*235),712*217/(475*166),472*300/(75*(980+164+5))])
    assert (a.holm<.05).all()
    h=read('history')
    assert np.isclose(h.iloc[0].RR,612*19192/(5786*1016))

def test_no_double_count():
    d=read('overlap')
    assert len(d)==d.title.nunique()==233
    assert (d.phase=='Acute').sum()==146
    assert (d.cosine>d.runner_up).all() and np.allclose(d.cosine,d.best)

def test_prefectures():
    d=read('long')
    assert not d.duplicated(['prefecture_code','year']).any()
    assert len(d)==47*22
    assert (d.cases_total==d.cases_male+d.cases_female).all()
    assert len(read('exposure'))==40

def test_panel_cv():
    d=read('panelcv')
    assert len(read('choices').drop_duplicates(['rep','fold']))==150
    assert d.query('model==0').auc.nunique()==1
    assert d.auc.between(0,1).all() and d.brier.between(0,1).all()
    assert len(read('interaction_genes'))==20751
