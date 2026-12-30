from pathlib import Path
from scipy.stats import binomtest,fisher_exact,chi2
import numpy as np,pandas as pd,re
from scipy.special import expit,logit
from scipy.optimize import brentq
O=Path('outputs/host10')
def parent():
    # Wave 16 publication; w17 via w18; 17-23 identified side; w24-27 single only; 28 marginal
    f=np.array([8,14,31,45,76,74,114,146,172,214,223,167,239])
    m=np.array([25,18,44,55,85,69,121,163,191,199,227,138,206])
    a=pd.DataFrame(dict(wave=np.arange(16,29),year=np.arange(1999,2024,2),f=f,m=m))
    a['mother_share']=m/(m+f)
    a.to_csv(O/'waves.csv',index=False)
    for l,h in [(16,16),(17,23),(24,27),(17,27),(25,27),(26,27)]:
        d=a[a.wave.between(l,h)]
        x,y=d.f.sum(),d.m.sum()
        print(l,h,x,y,y/(x+y),binomtest(y,x+y).proportion_ci())
    d=a[a.wave.between(17,27)]
    print('historical contrast',fisher_exact([[25,8],[d.m.sum(),d.f.sum()]]))
    return a
def historic(a):
    rates={}
    for l in (O/'w25.txt').read_text().splitlines():
        v=l.replace(',','').split()
        if len(v)>=7 and re.fullmatch('19[6-9][0-9]|200[0-9]|201[0-8]',v[0]) and all(re.fullmatch(r'\d+\.\d+',t) for t in v[4:7]):
            rates.setdefault(int(v[0]),list(map(float,v[5:7])))
    assert set(range(1965,2018))<=rates.keys()
    r=pd.DataFrame.from_dict(rates,orient='index',columns=['male','female']).sort_index()
    r.to_csv(O/'historical_rates.csv')
    # hypothetical effective lag in years between parent and child diagnoses
    out=[]
    for lag in (28,30,32,34):
        for gap in (0,2,4):
            for sd in (3,5,7):
                def avg(y,shift,sex):
                    yr=r.index.to_numpy()
                    wt=np.exp(-.5*((yr-y+shift)/sd)**2)+np.exp(-.5*((yr-y-1+shift)/sd)**2)
                    return np.average(r[sex],weights=wt)
                for lo,hi in [(21,27),(24,27),(26,27)]:
                    b=a[a.wave.between(lo,hi)]
                    q=np.array([avg(y,lag,'female')/avg(y,lag+gap,'male') for y in b.year])
                    n=(b.m+b.f).to_numpy()
                    k=brentq(lambda x: n@expit(np.log(q)+x)-b.m.sum(),-6,6)
                    out.append([lo,hi,lag,gap,sd,b.m.sum(),n@(q/(1+q)),np.exp(k)])
    x=pd.DataFrame(out,columns='start end lag gap sd observed expected multiplier'.split())
    x.to_csv(O/'scenarios.csv',index=False)
    print(x.groupby('start').multiplier.agg(['min','median','max']))
    print(x.query('lag==30 and gap==2 and sd==5'))
def overlap(n,f,m,s,u):
    excess=f+m+s-u
    rows=[]
    for both in range(max(0,f+m-u),min(f,m,excess)+1):
        p=f+m-both
        j=p+s-u
        tab=[[j,p-j],[s-j,n-u]]
        odds,pval=fisher_exact(tab)
        rows.append([both,p,j,odds,pval,(m-both)/(p-both),binomtest(m-both,p-both).pvalue])
    return pd.DataFrame(rows,columns='both_parents any_parent parent_and_sibling crude_OR fisher_p mother_only_share mcnemar_p'.split())
def sib():
    b=overlap(23774,239,206,683,1107)
    b.to_csv(O/'overlap.csv',index=False)
    print(b.loc[[0,8,9,21]].round(4).to_string(index=False))
    rows=[]
    for y,nb,ng,sb,sg in [(26,16236,12284,388,281),(27,12649,9281,241,187),(28,13688,10086,351,332)]:
        odds,p=fisher_exact([[sg,ng-sg],[sb,nb-sb]])
        rows.append([y,sg/ng,sb/nb,odds,p])
    print(rows)
    pd.DataFrame(rows,columns='wave girls boys odds p'.split()).to_csv(O/'siblings.csv',index=False)
if __name__=='__main__':
    historic(parent())
    sib()

def stress():
    from scipy.stats import norm
    vals=[]
    for wave,b,g in [(26,(136,142),(87,85)),(27,(110,67),(57,71))]:
        vals.append((wave,0,0,*fisher_exact([b,g])))
    for b in range(11):
        for g in range(12):
            vals.append((28,b,g,*fisher_exact([[141-b,108-b],[98-g,98-g]])))
    pd.DataFrame(vals,columns='wave both_boy both_girl OR p'.split()).to_csv(O/'parent_by_child.csv',index=False)
    print('sex pairing',vals[:3])
    v=pd.read_csv(O/'siblings.csv')
    counts=np.array([[281,12284-281,388,16236-388],[187,9281-187,241,12649-241],[332,10086-332,351,13688-351]])
    var=(1/counts).sum(axis=1)
    L=np.log(v.odds)
    old=np.average(L[:2],weights=1/var[:2])
    print('change by wave',np.exp(L[2]-old),2*norm.sf(abs(L[2]-old)/np.sqrt(var[2]+1/(1/var[:2]).sum())))
    print('unknown',17111-13688,12730-10086)
    for n in [0,round(2644*351/13688),round(2644*332/10086)]:
        x=int(np.ceil((332+n)*17111/12730-351))
        print('girls missing positive',n,'boys needed to erase',x,x/3423)
    a=pd.read_csv(O/'waves.csv')
    for wave in range(17,28):
        d=a[a.wave.between(17,27)&a.wave.ne(wave)]
        print('omit',wave,d.m.sum()/(d.m+d.f).sum())
if __name__=='__main__':stress()
