from pathlib import Path
import pandas as pd,numpy as np,re
from scipy.stats import fisher_exact,hypergeom
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import confint_proportions_2indep
O=Path('outputs/host11')
def stats(a,n,b,m):
    lo,hi=confint_proportions_2indep(a,n,b,m,compare='ratio',method='log')
    return [a,n,b,m,a/n/(b/m),lo,hi,fisher_exact([[a,n-a],[b,m-b]]).pvalue]
cols='exposed n control m RR lo hi p'.split()
def parent():
    rows=[]
    for key,a,b in [('sibling',5,382),('recurrence',6,1100),('initial_IVIG',49,27693),('additional_IVIG',14,3432),('any',8,1696),('dilatation',5,1047),('aneurysm',3,515)]:
        rows.append([key,*stats(a,49 if key=='additional_IVIG' else 65,b,27693 if key=='additional_IVIG' else 32201)])
    d=pd.DataFrame(rows,columns=['item']+cols)
    d['holm7']=multipletests(d.p,method='holm')[1]
    d.to_csv(O/'parent.csv',index=False)
    print(d.round(4).to_string(index=False))
    print('any varying events',[(k,stats(k,65,1696,32201)[-1]) for k in range(6,9)])
    rows=[]
    for key,h,g in [('male',39,18565),('infant',21,8434),('sibling',5,382),('recurrence',6,1100),('complete',50,26738),('initial_IVIG',49,27693)]:
        x=np.arange(max(0,1696-(32201-g)),min(g,1696)+1)
        pred=h*x/g+(65-h)*(1696-x)/(32201-g)
        rows.append([key,pred.min(),pred.max(),8/pred.max(),x[pred.argmax()]])
    q=pd.DataFrame(rows,columns='variable min_expected max_expected min_OE max_at'.split())
    q.to_csv(O/'standard.csv',index=False)
    print(q.round(3).to_string(index=False))
def tail(n,k,r,obs):
    # Conservative: permit every recurrence in each age band to have measured outcome.
    pmf=np.array([1.])
    for ni,ki,ri in zip(n,k,r):
        pmf=np.convolve(pmf,hypergeom.pmf(np.arange(min(ri,ki)+1),ni,ki,ri))
    assert np.isclose(pmf.sum(),1)
    return pmf[obs:].sum()
def recurrent():
    lines=Path('data/processed/m2_pdf_full/2023_24.txt').read_text().splitlines()
    def parse(i):
        t=re.sub(r'\([^)]*\)','',lines[i-1].replace(',',''))
        return list(map(int,re.findall('[0-9]+',t.split('歳')[-1])))
    rec=np.array([parse(i)[1] for i in range(1169,1174)])
    assert rec.tolist()==[44,444,442,359,26]
    rows=[]
    for phase,i in [('baseline',1980),('acute',2047),('month',2109)]:
        age=np.array([parse(k) for k in range(i,i+5)])
        first,repeat=np.array([parse(k) for k in (i+7,i+8)])
        assert (age[:,1:5].sum(axis=1)==age[:,-1]).all()
        assert (age.sum(axis=0)>=first+repeat).all()
        for label,idx in [('any',[5]),('small',[1]),('medium_plus',[2,3]),('giant',[3])]:
            n,m=repeat[0],first[0]
            a,b=repeat[idx].sum(),first[idx].sum()
            N,K=age[:,0],age[:,idx].sum(axis=1)
            upper=sum(rec*K/N)
            miss=1315-n
            worst=(a/1315)/((b+28520-m)/28520)
            erase=int(np.ceil(a-b*n/m-1e-9))
            rows.append([phase,label,*stats(a,n,b,m),upper,tail(N,K,rec,a),worst,erase])
    d=pd.DataFrame(rows,columns=['phase','label']+cols+['upper_age_E','upper_age_p','worst_RR','reclass_to_equal'])
    d['holm']=multipletests(d.p,method='holm')[1]
    d['upper_holm']=multipletests(d.upper_age_p,method='holm')[1]
    d.to_csv(O/'repeat.csv',index=False)
    print(d[['phase','label','exposed','control','RR','upper_age_E','upper_holm','worst_RR','reclass_to_equal']].round(4).to_string(index=False))
if __name__=='__main__':
    parent()
    recurrent()
