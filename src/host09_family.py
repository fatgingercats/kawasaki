from host09_scan import O
from scipy.stats import chi2,binomtest
import pandas as pd
def exact(m,f):
    return binomtest(m,m+f,8.4/16.1).pvalue
rows=[]
for group,n,e in [('all',33,16.1),('mother',25,8.4),('father',8,7.7)]:
    rows.append([group,n,e,n/e,chi2.ppf(.025,2*n)/2/e,chi2.ppf(.975,2*n+2)/2/e])
d=pd.DataFrame(rows,columns='group observed expected OE low high'.split())
d.to_csv(O/'family.csv',index=False)
print(d)
for i in range(9):print(i,exact(25,8+i))
print('later 17/31',binomtest(17,31).proportion_ci())
