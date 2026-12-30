"""Post hoc aggregate contrasts and counterexamples, Japanese survey 28."""
from pathlib import Path
import re, numpy as np, pandas as pd
from scipy.stats import fisher_exact
from scipy.optimize import milp, LinearConstraint, Bounds
root=Path(__file__).resolve().parents[1]
out=root/'outputs/age_final';out.mkdir(exist_ok=True)
s=(root/'data/processed/m2_pdf_full/2023_24.txt').read_text().split('\n')
def nums(line):
 t=re.sub(r'\([^)]*\)','',s[line-1]).replace(',','')
 return list(map(int,re.findall(r'\d+',t)))
def block(start,n,k):
 return np.array([nums(i)[-k:] for i in range(start,start+n)])
def save(name,rows):pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
age=['infant','1-2','3-4','5-9','10+']
N=np.array([4934,12473,7330,4667,437])
D=block(1030,11,4);T=block(1469,11,4)
assert D.sum(0).tolist()==[4931,19796,4667,436] and T.sum(0).tolist()==[4756,19172,4492,401]
timing=[]
for i,g in enumerate(['infant','1-4','5-9','10+']):
 timing.append(dict(age=g,first_n=D[:,i].sum(),first_day8plus=D[7:,i].sum(),ivig_n=T[:,i].sum(),ivig_day8plus=T[7:,i].sum()))
save('timing',timing)
profile=[];tests=[];delay=[]
def test(label,a,n,b,m):
 rr=(a/n)/(b/m);se=np.sqrt(1/a-1/n+1/b-1/m) if min(a,b)>0 else np.nan
 return dict(endpoint=label,old=a,n_old=n,infant=b,n_infant=m,RR=rr,lo=rr*np.exp(-1.96*se),hi=rr*np.exp(1.96*se),p=fisher_exact([[a,n-a],[b,m-b]])[1])
def holm(rows):
 mx=0
 for k,r in enumerate(sorted(rows,key=lambda x:x['p'])):
  mx=max(mx,(len(rows)-k)*r['p']);r['holm']=min(mx,1)
for phase,a,d in [('initial',1980,1998),('acute',2047,2065),('month',2109,2127)]:
 A=block(a,5,6);B=block(d,3,6)
 assert np.array_equal(A.sum(0),block(d+3,1,6)[0])
 assert (A[:,1:5].sum(1)==A[:,5]).all()
 for g,(n,x,y,z,u,total) in zip(age,A):
  profile.append(dict(phase=phase,age=g,n=n,small=x,medium=y,giant=z,unknown=u,any_cal=total,small_pct=100*x/n,medium_plus_pct=100*(y+z)/n,medium_plus_among_classified_pct=100*(y+z)/(x+y+z)))
 for label,v in [('small',A[:,1]),('medium_plus',A[:,2]+A[:,3]),('giant',A[:,3]),('any',A[:,5])]:
  r=test(phase+'_'+label,v[-1],A[-1,0],v[0],A[0,0])
  r['missing_floor']=(v[-1]/N[-1])/((v[0]+N[0]-A[0,0]+(A[0,4] if label!='any' else 0))/N[0])
  tests.append(r)
 weights=np.vstack([D[:4].sum(0),D[4:7].sum(0),D[7:].sum(0)]).T
 rates=(B[:,2]+B[:,3])/B[:,0]
 pred=weights@rates/weights.sum(1)
 delay.append(dict(phase=phase,infant_expected=pred[0],old_expected=pred[-1],mix_RR=pred[-1]/pred[0]))
 if phase=='acute': acute=A;days=B
holm(tests);save('tests',tests);save('profile',profile);save('delay_reference',delay)
tim=[test('first_day8plus',52,436,130,4931),test('IVIG_day8plus',85,401,198,4756)]
for name,start,index in [('dose_below2',1518,3),('nonresponse_or_relapse',1653,4)]:
 b=block(start,5,index+1);v=b[:,0]-b[:,3] if index==3 else b[:,4]
 tim.append(test(name,v[-1],b[-1,0],v[0],b[0,0]))
holm(tim);save('care',tim)
# 4 age bins x 4 first-visit strata x 6 statuses. Fix just one feasible
# missingness allocation; enough to prove non-identification, not sharp bounds.
def categories(X):
 return np.column_stack([X[:,1:5],X[:,0]-X[:,5]])
R=categories(acute);R=np.vstack([R[0],R[1]+R[2],R[3],R[4]])
C=categories(days);C=np.vstack([C,R.sum(0)-C.sum(0)])
W=np.column_stack([weights,np.array([4934,19803,4667,437])-weights.sum(1)])
missing=np.outer(W.sum(1)-R.sum(1),W.sum(0)-C.sum(1))/238
M=np.floor(missing).astype(int)
for i in range(4):
 while M[i].sum()<W[i].sum()-R[i].sum():
  j=np.argmax(np.where(M.sum(0)<W.sum(0)-C.sum(1),missing[i]-M[i],-1000));M[i,j]+=1
L=W-M
assert (L>=0).all() and (L.sum(0)==C.sum(1)).all()
idx=np.arange(80).reshape(4,4,5)
def example(reverse):
 rows=[];lb=[];ub=[]
 def add(ids,val,top=None):
  row=np.zeros(80);row[ids.flatten()]=1;rows.append(row);lb.append(val);ub.append(val if top is None else top)
 for i,j in np.ndindex(4,4):add(idx[i,j],L[i,j])
 for i,k in np.ndindex(4,5):add(idx[i,:,k],R[i,k])
 for j,k in np.ndindex(4,5):add(idx[:,j,k],C[j,k])
 for i in [0,3]:add(idx[i,3,1:3],0)
 for i,j in np.ndindex(4,3):
  add(idx[i,j,:4],0,int(0.30*L[i,j]))
  add(idx[i,j,1:3],1,int(0.24*L[i,j]))
 for j in range(3):
  r=np.zeros(80);r[idx[3,j,1:3]]=L[0,j];r[idx[0,j,1:3]]=-L[3,j]
  rows.append(r if reverse else -r);lb.append(-np.inf);ub.append(-1)
 cost=np.zeros(80);cost[idx[3,2,1:3]]=1 if reverse else -1
 res=milp(cost,integrality=1,bounds=Bounds(0,np.inf),constraints=LinearConstraint(rows,lb,ub))
 assert res.success,res.message
 x=np.rint(res.x).astype(int).reshape(4,4,5)
 assert np.array_equal(x.sum(1),R) and np.array_equal(x.sum(0),C) and np.array_equal(x.sum(2)+M,W)
 result=[]
 for i,j in np.ndindex(4,4):
  result.append(dict(age=['infant','1-4','5-9','10+'][i],day=['1-4','5-7','8+','unknown'][j],assessed=L[i,j],missing=M[i,j],small=x[i,j,0],medium=x[i,j,1],giant=x[i,j,2],unknown=x[i,j,3],none=x[i,j,4],medium_plus=x[i,j,1:3].sum()))
 save('hypothetical_'+('reverse' if reverse else 'higher'),result)
example(True);example(False)
# Necessary conditions for older observed rates <= infant in every known stratum.
# Relaxation: give older group full denominators, allow infant missing up to
# 25 in ANY band, permit unknown-day severe case to be older. Thus conservative.
from itertools import product
limits=[]
event=days[:,2]+days[:,3]
assert list(event)==[204,106,55] and 366-event.sum()==1
for miss in [0,1]:
 for a,b in product(range(22),repeat=2):
  c=21-miss-a-b
  if c<0:continue
  older=np.array([a,b,c]);den=weights[0]-25
  need=(older*den+weights[3]-1)//weights[3]
  if need.sum()>116 or np.any(need+older>event):continue
  limits.append(dict(unknown_old=miss,old_early=a,old_middle=b,old_late=c,infant_min_late=need[2],infant_max_early=min(event[0]-a,116-need[1]-need[2]),old_late_rate_floor=c/52))
assert limits
save('necessary_conditions',limits)
print(pd.DataFrame(limits).groupby('unknown_old').agg({'old_late':'min','infant_max_early':'max','infant_min_late':'min','old_early':'max'}).to_string())
from scipy.stats import chi2_contingency
other=[test('acute_medium_only',15,430,106,4909),test('acute_5plus_medium_plus',100,5055,116,4909),test('acute_5plus_any',364,5055,589,4909),test('Taiwan_table_5plus_any',84,745,245,2974),test('classified_severity',21,34,116,588)]
holm(other);save('sensitivity',other)
assert acute[3:,2:4].sum()==100
print(pd.DataFrame(other)[['endpoint','RR','lo','hi','p','holm']].to_string(index=False))
tab=acute[:,1:4]
print('age x small/medium/giant',chi2_contingency(tab)[:3])
print('age x small/medium_plus',chi2_contingency(np.column_stack([tab[:,0],tab[:,1:].sum(1)]))[:3])
for i in range(22):
 if fisher_exact([[21-i,409+i],[116,4793]])[1]>=.05: print('first unadjusted p>=.05 with',i,'reclassified');break
# verify previous surveys directly against the locally archived tables
hist=pd.read_csv(root/'outputs/host04/history.csv')
for wave,start in [(26,1199),(27,933)]:
 raw=(root/f'data/processed/m2_pdf_full/wave{wave}.txt').read_text().translate({ord('㻜')+k:ord('0')+k for k in range(-10,10)}).split('\n')
 for k,phase in enumerate(['presentation','acute','month']):
  r=hist[(hist.wave==wave)&(hist.phase==phase)&(hist.endpoint=='medium_plus')].iloc[0]
  for offset,side in [(6,'younger'),(8,'older')]:
   v=list(map(int,re.findall(r'\b\d+\b',raw[start+16*k+offset-1].replace(',',''))))
   assert (v[0],sum(v[3:5]))==(r[side+'_total'],r[side+'_cases'])
print('verified archived counts for waves 26,27')
# External reconstruction, PMC7389028 text and Table 3. Distinct reference ages.
ext=[]
for label,n,c,m in [('China_1to5',[266,59],[144,29],[9,18]),('Japan_1to4',[19639,430],[1135,34],[150,21])]:
 ext.extend([test(label+'_any',c[1],n[1],c[0],n[0]),test(label+'_medium_plus',m[1],n[1],m[0],n[0]),test(label+'_among_classified',m[1],c[1],m[0],c[0]-(5 if label.startswith('Japan') else 0))])
holm(ext);save('external',ext)
for key in ['higher','reverse']:
 d=pd.read_csv(out/f'hypothetical_{key}.csv')
 f=lambda g: d.loc[d.age==g,'medium_plus'].to_numpy()[:3]/d.loc[d.age==g,'assessed'].to_numpy()[:3]
 assert ((f('10+')-f('infant'))*(1 if key=='higher' else -1)>0).all()
print('Both counterexamples verified')
