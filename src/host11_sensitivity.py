from host11 import O,pd,np,stats
from scipy.stats import fisher_exact
from scipy.optimize import linprog
# Partition all cases by no initial IVIG, initial only and additional IVIG
def treatment():
    h=np.array([16,35,14])
    c=np.array([4508,24261,3432])
    assert sum(c)==32201 and sum(h)==65
    rows=[]
    for cap in [1,.5,.25,.15,.10]:
        res=linprog(-h/c,A_eq=[[1]*3],b_eq=[1696],bounds=[(0,s*cap) for s in c],method='highs')
        assert res.success
        rows.append([cap,-res.fun,8/-res.fun,*list(res.x/c)])
    df=pd.DataFrame(rows,columns='cap max_expected min_OE none initial_only additional'.split())
    df.to_csv(O/'ivig.csv',index=False)
    print(df.round(4))
    # Construct equal within-stratum risks to illustrate joint non-identification.
    # Put all six recurrences among 14 retreatments and use a separate stratum
    # for this intersection. All non-intersection cells have a common risk.
    N,M=65,32201
    for j in [100,200,300]:
        a=np.array([[6,N-6],[j,M-j]])
        risk=np.linalg.solve(a,[8,1696])
        print('intersection',j,risk)
def threshold():
    rows=[]
    for total,n,case,m in [(39,1285,566,28068),(16,1285,164,28068),(6,1285,30,28068)]:
        for base in [0,.25,.5,.75,1.]:
            k=int(np.ceil(base*total))
            rows.append([total,k,(total-k)/n/(case/m),(total-k)/(n-k)/(case/m),fisher_exact([[total-k,n-total],[case,m-case]]).pvalue])
    pd.DataFrame(rows,columns='positive residual fixed_denominator_RR excluded_RR excluded_p'.split()).to_csv(O/'residual.csv',index=False)
    for t in [0,1,2,3,4,5,6]:
        print('parental recurrent overlap',t,'remaining RR range',(8-t)/59/(1696/31101),(8-t)/59/(596/31101))
if __name__=='__main__':
    treatment()
    threshold()
