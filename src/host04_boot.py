from host04_lib import *
d=pd.read_csv(out/'plasma_input.csv')
rng=np.random.default_rng(17156)
X=np.c_[np.ones(len(d)),d.age,d.sex,d.day,d.cal,d.axcal]
y=d.v.values
def coef(A,b):
 B=np.linalg.pinv(A);h=(A*B.T).sum(1)
 e=b-A@(B@b)
 return B[-1]@b,(B[-1]/(1-h))**2@(e**2)
beta,var=coef(X,y)
L=X[:,:-1]
P=np.linalg.pinv(L)
fit=L@(P@y);err=(y-fit)/(1-(L*P.T).sum(1))
exceed=0
for _ in range(200):
 v=fit[:,None]+err[:,None]*rng.choice([-1,1],size=(len(d),500))
 b,s=coef(X,v)
 exceed+=(abs(b/np.sqrt(s))>=abs(beta/np.sqrt(var))).sum()
print('wild bootstrap HC3',beta,(1+exceed)/100001)
loo=[coef(np.delete(X,i,0),np.delete(y,i))[0] for i in range(len(d))]
print('loo',min(loo),max(loo))
draws=[]
for _ in range(100):
 idx=rng.integers(len(d),size=(100,len(d)))
 a=X[idx];b=y[idx]
 draws.extend((np.linalg.pinv(a)@b[:,:,None])[:,-1,0])
print('case bootstrap 95%',np.quantile(draws,[.025,.975]))
