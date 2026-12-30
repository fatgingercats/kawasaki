import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from host12 import firth,np,binomtest
from host12_wall import exact

def test_firth_two_groups():
    x=np.c_[np.ones(90),[1]*10+[0]*80]
    y=np.array([1]*5+[0]*5+[1]*11+[0]*69)
    assert np.isclose(np.exp(firth(x,y)[0][1]),69.5/11.5)
    assert np.isclose(binomtest(11,16).pvalue,.210113525390625)

def test_exact_labels():
    a,p=exact(np.array([1.,1.,0.,0.]),2)
    assert a==1 and np.isclose(p,1/3)
