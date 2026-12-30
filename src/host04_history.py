from pathlib import Path
import numpy as np,pandas as pd,re
out=Path('outputs/host04')
rows=[]
for wave,start in [(26,1199),(27,933)]:
 lines=Path(f'data/processed/m2_pdf_full/wave{wave}.txt').read_text().translate({ord('㻜')+k:ord('0')+k for k in range(-10,10)}).split('\n')
 def vals(i):return list(map(int,re.findall(r'\b\d+\b',lines[i-1].replace(',',''))))
 def put(phase,endpoint,u,v,n,m):
  rr=u*m/(n*v)
  se=(1/u-1/n+1/v-1/m)**.5
  rows.append([wave,phase,endpoint,u,n,v,m,rr,rr*np.exp(-1.96*se),rr*np.exp(1.96*se)])
 if wave==26:
  n=sum(vals(i)[1] for i in range(713,717));m=24978-n
  assert n==5786,n
  a=np.array([[int(t) for t in lines[i-1].split() if t.isdigit()] for i in range(2007,2010)])
  assert (a[:,1:].sum(1)==a[:,0]).all()
  for label,(i,j) in zip(['all','Z_recorded_positive','mm_recorded_positive'],zip(a[0],a[1:].sum(0))):put('ever',label,i,j,n,m)
  put('ever','Z_infant_vs_all_ref',a[0,1],a[1:,0].sum(),n,m)
 for k,phase in enumerate(['presentation','acute','month']):
  i=start+16*k
  y,o=map(lambda j:np.array(vals(j)),[i+6,i+8])
  assert np.array_equal(y+o,vals(i))
  for label,c in [('small',2),('medium',3),('giant',4),('valve',7),('medium_plus',slice(3,5))]:
   put(phase,label,y[c].sum(),o[c].sum(),y[0],o[0])
df=pd.DataFrame(rows,columns='wave phase endpoint younger_cases younger_total older_cases older_total RR low high'.split())
df.to_csv(out/'history.csv',index=False);print(df.round(3).to_string(index=False))
