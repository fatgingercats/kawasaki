from host04_lib import matrix,raw
from host03_modules import modules
from pathlib import Path
from scipy.stats import fisher_exact,binomtest,norm
from scipy.special import expit
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import confint_proportions_2indep
import statsmodels.formula.api as sm
import numpy as np,pandas as pd,csv,gzip
O=Path('outputs/host12')
def clinical():
    for a,b,c,d in [(5,5,11,69),(15,46,5,105),(12,49,24,86),(15,12,5,24)]:
        print(a,b,c,d,'RR',a/(a+b)/(c/(c+d)),confint_proportions_2indep(a,a+b,c,c+d,compare='ratio',method='log'),fisher_exact([[a,b],[c,d]]))
    print('McNemar',binomtest(11,16).pvalue)
    print('concordance sensitivity')
    for k in range(6):
        print(k,fisher_exact([[5-k,5+k],[11+k,69-k]]).pvalue)
def firth(X,y):
    b=np.zeros(X.shape[1])
    for _ in range(250):
        p=expit(X@b)
        w=p*(1-p)
        inv=np.linalg.inv((X.T*w)@X)
        h=w*((X@inv)*X).sum(1)
        change=inv@X.T@(y-p+h*(.5-p))
        b+=change
        if max(abs(change))<1e-8:return b,np.sqrt(np.diag(inv))
    raise ValueError('no convergence')
def titles(n):
    with gzip.open(raw/f'geo/GSE{n}_series_matrix.txt.gz','rt') as f:
        return next(r[1:] for r in csv.reader(f,delimiter='\t') if r and r[0]=='!Sample_title')
def host(subset=False):
    m=matrix(63881)
    assert list(m.patient_id)==titles(63881)
    m.index=m.patient_id.str.replace('[AC]$','',regex=True)
    a=m[m.phase=='Acute'].copy()
    c=m[m.phase=='Convalescent'].copy()
    assert a.index.is_unique and c.index.is_unique and set(c.index)<=set(a.index)
    for v in ['aneurysm','ivig','Sex']:assert (a.loc[c.index,v]==c[v]).all()
    older=set(t.split()[0][2:] for t in titles(9864))|set(t.split('_')[0][1:] for t in titles(18606))
    d=pd.DataFrame(dict(r=(a.ivig=='Resistant')*1,aneur=(a.aneurysm=='Aneurysm')*1,dil=(a.aneurysm=='Dilated')*1,age=np.log2(a.age_month.astype(float)),sex=a.Sex.astype(float),day=a.doi.astype(float)))
    if subset:
        d=d[a.patient_id.isin(titles(73463))]
    print('cross',pd.crosstab(d.r,a.aneurysm))
    print('overlap',len(set(d.index)&older))
    result=[]
    for tag,x in [('all',d),('exclude_old',d[~d.index.isin(older)]),('>=12m',d[d.age>=np.log2(12)]),('day4_8',d[d.day.between(4,8)])]:
        for label,sel,y in [('aneur',x.dil==0,'aneur'),('dilation',x.aneur==0,'dil'),('aneur_vs_dilation',x.dil+x.aneur>0,'aneur'),('aneur_vs_rest',x.r>=0,'aneur')]:
            u=x[sel]
            X=np.c_[np.ones(len(u)),u[['r','age','sex','day']]]
            b,se=firth(X,u[y].values)
            result.append([tag,label,len(u),u[y].sum(),*np.exp(b[1]+np.array([0,-1.96,1.96])*se[1]),2*norm.sf(abs(b[1]/se[1]))])
    q=pd.DataFrame(result,columns='subset outcome n cases OR lo hi p'.split())
    q.to_csv(O/'firth.csv',index=False)
    print(q.round(3).to_string(index=False))
    rows=[]
    for label in ['B','T','myeloid','neutrophil','plasma','platelet']:
        genes=[g for g in modules[label].split() if g in m and m[g].std()>0]
        z=((m[genes]-m[genes].mean())/m[genes].std()).mean(axis=1)
        za=z[m.phase=='Acute']
        zc=z[m.phase=='Convalescent']
        for phase,value in [('acute',za),('recovery',zc),('change',za-zc)]:
            u=d.assign(v=value).dropna()
            fit=sm.ols('v~r+aneur+dil+age+sex+day',u).fit(cov_type='HC3')
            for term in ['r','aneur','dil']:
                rows.append([label,','.join(genes),phase,len(u),term,fit.params[term],fit.bse[term],fit.pvalues[term]])
    q=pd.DataFrame(rows,columns='module genes phase n term beta se p'.split())
    q['q']=multipletests(q.p,method='fdr_bh')[1]
    q.to_csv(O/'modules.csv',index=False)
    print(q.nsmallest(6,'p').round(5).to_string(index=False))
if __name__=='__main__':
    clinical()
    host()
    O=O/'subset'
    O.mkdir(exist_ok=True)
    host(True)
