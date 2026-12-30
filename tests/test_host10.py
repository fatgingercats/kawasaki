import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from host10_family import overlap

def test_family_overlap():
    r=overlap(23774,239,206,683,1107)
    assert len(r)==22
    assert (r.any_parent + 683 - r.parent_and_sibling == 1107).all()
    assert (r.crude_OR>1).sum()==9
    assert (r.fisher_p[:2]<.05).all() and r.fisher_p[2]>.05
    assert r.mcnemar_p.min()>.1

def test_no_overlap():
    r=overlap(100,3,4,5,12)
    assert len(r)==1 and r.iloc[0].parent_and_sibling==0
