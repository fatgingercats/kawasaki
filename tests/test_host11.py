from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from host11 import stats,tail
def test_fisher_parent():
    assert stats(8,65,1696,32201)[-1]<.05<stats(7,65,1696,32201)[-1]
def test_age():
    assert np.isclose(tail([4,4],[2,2],[1,1],2),.25)
    assert tail([4],[2],[1],2)==0
def test_proofs():
    d=np.load('outputs/host11/feasible.npz')
    assert len(d.files)==18
    for name in d.files:
        t=d[name]
        assert (t>=0).all() and t.sum()==29841
        assert np.array_equal(t.sum((0,2,3,4)),[28520,1315,6])
        assert t[:,1,1,:,:].sum()==73 and t[:,1,:,:,1].sum()==39
        if name.startswith('strict'):assert t[:,:,1,1,:].sum()==1138
        if name.startswith('nested'):assert t[:,:,1,0,:].sum()==0
