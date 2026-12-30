from host04_lib import *
from host03_modules import modules
from scipy.special import expit
m=matrix(63881)
a=m[m.phase=='Acute']
age=np.log2(a.age_month.astype(float))
x=np.c_[age,a.Sex.astype(float),a.doi.astype(float)]
y=(a.aneurysm!='Normal').values.astype(int)
def fit(X,y):
 w=np.zeros(X.shape[1]);p=np.eye(len(w))*3;p[0,0]=0
 for _ in range(30):
  q=expit(X@w);step=np.linalg.solve((X.T*(q*(1-q)))@X+p,X.T@(y-q)-p@w)
  w+=step
  if abs(step).max()<1e-8:break
 return w
def z(X,tr):
 return (X-X[tr].mean(0))/X[tr].std(0)
rows=[]
for key in ['plasma','B','neutrophil','T']:
 X=a[a.columns.intersection(modules[key].split())].values.astype(float)
 rng=np.random.default_rng(511)
 pred=np.zeros((30,len(y),3))
 for rep in range(30):
  f=np.zeros(len(y))
  for i in (0,1):
   idx=rng.permutation(np.where(y==i)[0]);f[idx]=np.arange(len(idx))%5
  for k in range(5):
   tr=f!=k;t=~tr
   b=z(x,tr);s=z(z(X,tr).mean(1),tr)
   A=np.c_[np.ones(len(y)),b,s,s*b[:,0]]
   for j in range(3):
    U=A[:,:4+j];pred[rep,t,j]=expit(U[t]@fit(U[tr],y[tr]))
 for j,V in enumerate(pred.mean(0).T):
  rows.append([key,j,mannwhitneyu(V[y==1],V[y==0]).statistic/(sum(y)*sum(1-y)),np.mean((V-y)**2)])
d=pd.DataFrame(rows,columns=['panel','model','auc','brier'])
d.to_csv(out/'panelcv.csv',index=False);print(d)
sets={**modules,**{g:g for g in genes}}
for line in open(raw/'reactome/ReactomePathways.gmt'):
 name,id,*gl=line.strip().split('\t')
 if id in ['R-HSA-9942503','R-HSA-202430','R-HSA-210991','R-HSA-983695','R-HSA-196757']:sets[id]=' '.join(gl)
arrays=[a[a.columns.intersection(gl.split())].values.astype(float) for gl in sets.values()]
assert len(arrays)==20
rng=np.random.default_rng(511)
choice=[]
for rep in range(30):
 f=np.zeros(len(y))
 for i in (0,1):
  idx=rng.permutation(np.where(y==i)[0]);f[idx]=np.arange(len(idx))%5
 for k in range(5):
  tr=f!=k;t=~tr
  b=z(x,tr);B=np.c_[np.ones(len(y)),b]
  S=z(np.column_stack([z(X,tr).mean(1) for X in arrays]),tr)
  C=np.c_[B,y,b[:,0]*y][tr]
  inv=np.linalg.pinv(C)
  res=S[tr]-C@(inv@S[tr])
  var=(inv[-1]/(1-(C*inv.T).sum(1)))**2@(res**2)
  best=np.argmax(abs(inv[-1]@S[tr])/np.sqrt(var))
  s=S[:,best];choice.append([rep,k,list(sets)[best]])
  A=np.c_[B,s,s*b[:,0]]
  for j in range(3):
   U=A[:,:4+j];pred[rep,t,j]=expit(U[t]@fit(U[tr],y[tr]))
for j,V in enumerate(pred.mean(0).T):
 rows.append(['train_selected',j,mannwhitneyu(V[y==1],V[y==0]).statistic/(sum(y)*sum(1-y)),np.mean((V-y)**2)])
d=pd.DataFrame(rows,columns=['panel','model','auc','brier'])
d.to_csv(out/'panelcv.csv',index=False);print(d.tail(3))
choices=pd.DataFrame(choice,columns=['rep','fold','feature'])
choices.to_csv(out/'choices.csv',index=False);print(choices.feature.value_counts())
