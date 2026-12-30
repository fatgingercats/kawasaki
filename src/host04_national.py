from host04_lib import *
from scipy.stats import fisher_exact
import hashlib
src=Path('data/processed/m2_pdf_full/2023_24.txt')
print(hashlib.sha256(src.read_bytes()).hexdigest())
lines=src.read_text().split('\n')
def extract(n):
 l=lines[n-1]
 s=re.sub(r'\([^)]*\)','',l.replace(',',''))
 return [int(u) for u in re.findall(r'\b[0-9]+\b',s.split('歳')[-1].replace('以上','').replace('以降','').split('病⽇')[-1].split('か⽉')[-1])]
def get(n,length=5):
 return np.array([extract(i) for i in range(n,n+length)])
ages=['under1','1-2','3-4','5-9','10plus']
total=get(209)[:,0];assert total.sum()==29841
atyp=get(1003,8)[:,2];atyp=np.r_[atyp[:2].sum(),atyp[2:4].sum(),atyp[4:6].sum(),atyp[6:]]
assert sum(atyp)==406
visit=get(1030,11)[:,1:];ivig=get(1469,11)[:,1:]
assert visit.sum()==29830 and ivig.sum()==28821
def merge(x):return np.r_[x[0],x[1]+x[2],x[3:]]
res=[];rat=[]
for label,start,tot in [('presentation',1980,29614),('acute',2047,29603),('month',2109,29358),('valve_first',2173,29684),('valve_acute',2212,29704),('valve_month',2252,29580),('IVIG_failure_relapse',1653,28810)]:
 print(label,start,extract(start))
 a=get(start)
 n=a[:,0]
 if tot:assert sum(n)==tot,(label,n)
 assert (n<=total).all()
 outcomes={'all':a[:,-1]}
 if label.startswith('valve'):outcomes={'valve':a[:,1]}
 elif label!='IVIG_failure_relapse':
  assert (a[:,1:5].sum(1)==a[:,5]).all()
  outcomes.update(large=a[:,2]+a[:,3],giant=a[:,3])
 for kind,e in outcomes.items():
  for age,den,num in zip(ages,n,e):res.append([label,kind,age,den,num,num/den])
  N=merge(n);E=merge(e);T=merge(total);A=merge(atyp)
  for i in [0,2,3]:
   p=fisher_exact([[E[i],N[i]-E[i]],[E[1],N[1]-E[1]]]).pvalue
   rr=(E[i]/N[i])/(E[1]/N[1])
   se=np.sqrt(1/E[i]-1/N[i]+1/E[1]-1/N[1]) if E[i]>0 else np.nan
   worst=(E[i]/T[i])/((E[1]+T[1]-N[1])/T[1])
   excl=(max(0,E[i]-A[i])/(T[i]-A[i]))/min(1,(E[1]+T[1]-N[1])/(T[1]-A[1]))
   rat.append([label,kind,['infant','ref','5-9','10plus'][i],rr,rr*np.exp(-1.96*se),rr*np.exp(1.96*se),p,worst if kind=='all' and label!='IVIG_failure_relapse' else None,excl if kind=='all' and label!='IVIG_failure_relapse' else None])
s=pd.DataFrame(res,columns='phase endpoint age n cases rate'.split())
s.to_csv(out/'japan_outcomes.csv',index=False)
r=pd.DataFrame(rat,columns='phase endpoint age RR low high p missing_min exclude_atyp_min'.split())
r['q']=multipletests(r.p,method='fdr_bh')[1];r.to_csv(out/'japan_ratios.csv',index=False)
print(r[r.age=='infant'].round(5))
for a in [visit,ivig]:print('by day4',a[:4].sum(0)/a.sum(0),'day8+',a[7:].sum(0)/a.sum(0))
# Partial identification over joint tables: age x visit x atypical x outcome
from itertools import product
from scipy.optimize import linprog
cells=np.array(list(product(range(4),range(4),range(2),range(3))))
age,day,typ,status=cells.T
T=merge(total);A=merge(atyp)
days=np.stack([visit[:4].sum(0),visit[4:7].sum(0),visit[7:].sum(0),T-visit.sum(0)],axis=1)
def split3(n,k,e):return np.array([k,n-k,e-n])
bounds=[]
for phase,start,daystart,typstart in [('presentation',1980,1998,1992),('acute',2047,2065,2059),('month',2109,2127,2121)]:
 a=get(start);f=get(daystart,3);at=extract(typstart)
 N=merge(a[:,0]);E=merge(a[:,5])
 M=[];rhs=[]
 def add(mask,r):
  M.append(mask.astype(float));rhs.append(r)
 for i in range(4):
  for j in range(4):add((age==i)&(day==j),days[i,j])
  add((age==i)&(typ==1),A[i])
  for k,n in enumerate(split3(N[i],E[i],T[i])):add((age==i)&(status==k),n)
 for j,u in enumerate(f):
  for k,n in enumerate(split3(u[0],u[-1],days[:,j].sum())):add((day==j)&(status==k),n)
 for k,n in enumerate(split3(at[0],at[-1],A.sum())):add((typ==1)&(status==k),n)
 def extremum(i,mask,high):
  denominator=((age==i)&mask).astype(float)
  numerator=denominator*((status==0)|((status==2)&high))
  ratio=0.
  for _ in range(30):
   lp=linprog((numerator-ratio*denominator)*(-1 if high else 1),A_eq=M,b_eq=rhs,method='highs',options={'threads':1})
   assert lp.success,lp.message
   new=(lp.x@numerator)/(lp.x@denominator)
   if abs(new-ratio)<1e-10:return new
   ratio=new
  raise RuntimeError()
 for label,mask in [('visit_le7',day<2),('exclude_atyp',typ==0),('both',(day<2)&(typ==0)),('visit_le4',day==0)]:
  hi=extremum(1,mask,True)
  for i in [0,2,3]:
   if (days[i,0]<=A[i]):continue
   lo=extremum(i,mask,False)
   bounds.append([phase,label,i,lo,hi,lo/hi])
b=pd.DataFrame(bounds,columns='phase exclusion age_index lower_rate upper_ref lower_RR'.split())
print(b[b.age_index==0].round(5));b.to_csv(out/'bounds.csv',index=False)
# Simpler audit of conservative bound for acute CAL without solver
assert A[0]==122 and A[1]==190
assert days[0,:2].sum()==4801 and days[1,:2].sum()==18908
# assume every excluded infant had a lesion, every missing infant outcome negative,
# every missing reference positive; among 190 atypical reference at least 167 CAL
lo=(589-133-122)/(4934-133-122)
hi=(1135+164-(190-(406-383)))/(19803-895-190)
print('analytic check',lo,hi,lo/hi)
assert 1<lo/hi<=b.query("phase=='acute' and exclusion=='both' and age_index==0").lower_RR.iloc[0]+1e-10
