from scipy.stats import binomtest, fisher_exact
assert 20+10==30 and 12+5==17
for name,k,n in [('original tissue',20,20),('infant control',1,20),('new tissue',10,10),('pooled tissue',30,30),('original peptide',12,12),('new OR endpoint',5,5)]:
    a,b=binomtest(k,n).proportion_ci()
    print(name,k,n,round(a,4),round(b,4))
print("original Fisher",fisher_exact([[20,0],[1,19]])[1])
print("peptide responders bounds",12,17)
