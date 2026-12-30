from host04_lib import *
from scipy.special import expit
# Outcome-free construction: sample-wise ranks of 20k genes, then sets, no phenotype-driven whole-sample scaling.
m=matrix(63881)
x=m[m.phase=='Acute'].copy()
expr=x.iloc[:,list(x.columns).index('tissue')+1:].apply(pd.to_numeric).dropna(axis=1)
V=expr.rank(pct=True,axis=1)
D={}
for line in open(raw/'reactome/ReactomePathways.gmt'):
 name,id,*gl=line.strip().split('\t')
 ids=V.columns.intersection(gl)
 if 10<=len(ids)<=250 and len(ids)>=len(gl)*.5:D[id]=V[ids].mean(axis=1)
P=pd.DataFrame(D)
cov=np.column_stack([np.log1p(x.age_month.astype(float)),x.Sex.astype(float),x.doi.astype(float)])
def calc(A,y):
 w=np.zeros(A.shape[1])
 for _ in range(18):
  p=expit(A@w);pen=np.full(len(w),3.);pen[0]=0
  step=np.linalg.solve(A.T@(A*(p*(1-p))[:,None])+np.diag(pen),A.T@(y-p)-pen*w)
  w+=step
  if np.max(abs(step))<1e-6:break
 return w
def auc(y,v):return stats.mannwhitneyu(v[y==1],v[y==0]).statistic/(sum(y)*sum(1-y))
def cv(idx,yy,seed=21,nrep=20):
 R=np.random.default_rng(seed)
 Y=yy[idx]
 L=[cov[idx],V[genes].values[idx],P.values[idx],V.values[idx]]
 preds=np.empty((nrep,len(Y),4))
 for rep in range(nrep):
  folds=np.empty(len(Y),int)
  for k in [0,1]:
   ii=R.permutation(np.where(Y==k)[0]);folds[ii]=np.arange(len(ii))%5
  for k in range(5):
   tr=folds!=k;te=~tr
   for j,l in enumerate(L):
    std=l[tr].std(axis=0);z=(l-l[tr].mean(axis=0))/np.where(std>1e-9,std,1)
    if not j:A=np.c_[np.ones(len(Y)),z];B=A
    else:
     if j>=2:
      yy0=Y[tr]-B[tr]@np.linalg.lstsq(B[tr],Y[tr],rcond=None)[0]
      best=np.argsort(-abs(z[tr].T@yy0))[:5]
      z=z[:,best]
     A=np.c_[B,z]
    preds[rep,te,j]=expit(A[te]@calc(A[tr],Y[tr]))
 rows=[]
 for j in range(4):
  v=preds[:,:,j].mean(0);scores=[auc(Y,q) for q in preds[:,:,j]]
  rows.append([j,len(Y),Y.sum(),auc(Y,v),np.mean((Y-v)**2),np.min(scores),np.max(scores)])
 return rows
rows=[]
for name,mask,y in [('CAL',np.ones(len(x),bool),x.aneurysm!='Normal'),('CAA',x.aneurysm!='Dilated',x.aneurysm=='Aneurysm'),('CAL_noOFI',x.phenotype!='OFI',x.aneurysm!='Normal')]:
 for row in cv(np.array(mask),y.values.astype(int)):rows.append([name]+row)
 print(rows[-4:],flush=True)
pd.DataFrame(rows,columns='outcome model n events auc brier min_repeat max_repeat'.split()).to_csv(out/'prediction.csv',index=False)
