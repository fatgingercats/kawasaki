import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import host05_shared as sh
import host05_transition as tr
root=sh.out

def test_shared_integer_certificates():
    d=pd.read_csv(root/'shared.csv')
    x=np.load(root/'proofs.npz')['tables']
    assert len(d)==len(x)==54
    assert np.all(x>=0) and np.all(sh.A@x.T==sh.b[:,None])
    for row,v in zip(d.itertuples(),x):
        H=sh.objective(row.phase,row.subset,row.endpoint)
        assert np.all(H@v==row[4:8])
        assert np.isclose(sh.ratio(H@v),row.sharp)
    acute=d.query("phase=='acute' and endpoint=='any'").set_index('subset')
    assert np.isclose(acute.loc['early_no_B','sharp'],336*259/75/1132)
    assert acute.loc['typical','sharp']==.75

def test_transition_threshold():
    d=pd.read_csv(root/'transitions.csv')
    z=d.query("outcome=='coronary' and event=='unknown_as_adverse' and error=='negative'").set_index('cap')
    assert np.isclose(z.loc[0,'floor_RR'],259*19014/4604/669)
    assert z.loc[400,'min_RD']>0 and z.loc[10000,'min_RD']<0
    assert np.ceil(259*19014/4604)-669==401==z.loc[0,'reversal_count']
    for key,x in np.load(root/'reversals.npz').items():
        A,b=tr.build(key.startswith('valve'))
        assert np.all(x>=0) and np.all(A@x==b)

def test_subgroup_witness():
    A,b=tr.build()
    for f in ['counter','early']:
        for k,x in np.load(root/(f+'.npz')).items():
            assert (x>=0).all() and np.all(A@x==b)
            name=k.rsplit('_',1)[0] if f=='counter' else 'early'
            m={'early':tr.day<2,'no_B':tr.typ!=1,'early_no_B':(tr.day<2)&(tr.typ!=1),'typical':tr.typ==0,'early_typical':(tr.day<2)&(tr.typ==0)}[name]
            den=np.array([m&(tr.first==1)&(tr.age==i) for i in [0,1]])
            num=den&np.array([tr.peak==0,(tr.peak==0)|((tr.peak==2)&k.endswith('worst'))])
            rates=(num@x)/(den@x)
            assert rates[0]<=rates[1]
            if name=='no_B':
                assert ((tr.first==0)&(tr.peak==1))@x==0
