from host11 import O,np,pd,re,Path
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csr_matrix
from scipy.stats import norm
from scipy.optimize import brentq

def solve():
    lines=Path('data/processed/m2_pdf_full/2023_24.txt').read_text().splitlines()
    def read(i):
        t=re.sub(r'\([^)]*\)','',lines[i-1].replace(',',''))
        return np.array(list(map(int,re.findall('[0-9]+',t.split('歳')[-1]))))
    N=np.array([read(i)[0] for i in range(209,214)])
    g=np.array([read(i)[[2,1]] for i in range(1169,1174)])
    g=np.c_[g,N-g.sum(1)]
    a,r,b,x,y=np.indices((5,3,3,3,3)).reshape(5,-1)
    # first, repeat, unknown. For outcomes: 0 negative, 1 positive, 2 missing
    A=[];v=[]
    def add(mask,count):
        A.append(mask)
        v.append(count)
    for i,j in np.ndindex(g.shape):add((a==i)&(r==j),g[i,j])
    for u,k in zip((b,x,y),(1980,2047,2109)):
        for i in range(5):
            t=read(k+i)
            add((a==i)&(u==1),t[-1])
            add((a==i)&(u==2),N[i]-t[0])
        for j in range(2):
            t=read(k+7+j)
            add((r==j)&(u==1),t[-1])
            add((r==j)&(u==2),g[:,j].sum()-t[0])
    M=csr_matrix(np.array(A,dtype=float))
    out=[];proof={}
    for scenario,forbid in [('free',a<0),('nested',(b==1)&(x==0)),('strict',(b==1)&(x!=1))]:
        for label,event in [('acute_after_negative',(b==0)&(x==1)),('month_after_negative',(b==0)&(y==1)),('present_and_month',(b==1)&(y==1))]:
            for side in [-1,1]:
                obj=event*((r==1)*27238.-(r==0)*1234.) if label!='present_and_month' else event*(r==1)*1.
                res=milp(obj*side,integrality=1,bounds=Bounds(0,np.where(forbid,0,29841)),constraints=LinearConstraint(M,v,v),options={'mip_rel_gap':0})
                assert res.success,res.message
                w=np.rint(res.x).astype(int)
                assert (M@w==v).all() and not w[forbid].sum() and min(w)>=0
                proof[f'{scenario}_{label}_{side}']=w.reshape(5,3,3,3,3)
                p,q=[w[event&(r==j)].sum() for j in range(2)]
                out.append([scenario,label,'min' if side==1 else 'max',p,q,q/1234-p/27238 if label!='present_and_month' else np.nan])
    d=pd.DataFrame(out,columns='restriction target bound first repeat difference'.split())
    d.to_csv(O/'joint.csv',index=False)
    print(d.to_string(index=False))
    np.savez_compressed(O/'feasible.npz',**proof)
def precision():
    z=norm.ppf(.975)
    rows=[]
    for p in [.005,.01,.02,.03,.05]:
        def sig(rr):
            return np.log(rr)/np.sqrt((1-p*rr)/(1777*p*rr)+(1-p)/(87948*p))
        rows.append([p,1777*p,np.exp(z/sig_scaled(p)),brentq(lambda r:sig(r)-z-norm.ppf(.8),1,5)])
    d=pd.DataFrame(rows,columns=['hypothetical_rate','expected','upper_if_RR1','RR80'])
    d.to_csv(O/'precision.csv',index=False)
    print(d)
def sig_scaled(p):return 1/np.sqrt((1-p)/p*(1/1777+1/87948))
if __name__=='__main__':
    solve()
    precision()
