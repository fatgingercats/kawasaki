from scipy.stats import fisher_exact,binomtest
import csv
groups=dict(early=(1,11),late=(5,8),fever=(1,9),infant=(0,17),remote=(6,7),older=(7,27))
def test(a,b):
    x,n=a;y,m=b
    return fisher_exact([[x,n-x],[y,m-y]],alternative='two-sided')[1]
with open('outputs/host14/results.csv','w') as f:
    w=csv.writer(f)
    w.writerow(['group','positive','n','exact_low','exact_high'])
    for g,(x,n) in groups.items():w.writerow([g,x,n,*binomtest(x,n).proportion_ci()])
pairs=[('late','early'),('late','fever'),('early','fever'),('late','infant'),('early','infant')]
p=[test(groups[a],groups[b]) for a,b in pairs]
assert abs(p[1]-test((1,9),(5,8)))<1e-10
with open('outputs/host14/tests.csv','w') as f:
    w=csv.writer(f);w.writerow(['a','b','difference','Fisher','Holm_serum'])
    adj=0
    for k,i in enumerate(sorted(range(len(p)),key=p.__getitem__)):
        a,b=pairs[i];x,n=groups[a];y,m=groups[b]
        adj=max(adj,min(1,(len(p)-k)*p[i]))
        w.writerow([a,b,x/n-y/m,p[i],adj])
    w.writerow(['remote','older',6/7-7/27,test(groups['remote'],groups['older']),'NA'])
    w.writerow(['late_one_reclassified','early',4/8-1/11,test((4,8),(1,11)),'NA'])
