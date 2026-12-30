import pandas as pd,numpy as np
from scipy.stats import norm,t
from statsmodels.stats.multitest import multipletests
from host09_scan import O
regions={1:(159,164),4:(182,188),6:(24,36),8:(9,14),19:(38,43),20:(43,48)}
def blocks(x,c):
    a,b=regions.get(c,(-10,-8))
    x['outside']=~x.pos.between(a*1e6,b*1e6)
    x['zj']=np.sign(x.bj)*norm.isf(x.pj/2)
    x['ze']=np.sign(x.be)*norm.isf(x.pe/2)
    assert np.isfinite(x[['ze','zj']]).all().all()
    parts=[]
    for tag,s in [('all',x),('outside',x[x.outside]),('strict',x[x.outside&x.af.between(.05,.95)&(x.r2>=.95)]),('dropchr',x if c not in regions else x.iloc[:0]),('poland',x[x.outside&x.zp.notna()])]:
        if not len(s):continue
        u=s.zj
        v=s.zp if tag=='poland' else s.ze
        for width in (1,2,5):
            z=pd.DataFrame(dict(block=s.pos//(width*1000000),cross=u*v,sign=np.sign(u*v),magnitude=(u*u-1)*(v*v-1)))
            g=z.groupby('block')
            d=g.mean()
            d['n']=g.size()
            parts.append(d.assign(chrom=c,tag=tag,width=width).reset_index())
    return pd.concat(parts)
def main():
    allb=pd.concat([blocks(pd.read_csv(O/f'chr{c}.csv.gz'),c) for c in range(1,23)])
    allb.to_csv(O/'blocks.csv',index=False)
    out=[]
    for (tag,width),d in allb.groupby(['tag','width']):
        for m in ['cross','sign','magnitude']:
            grouped=d.groupby('chrom')[m].agg(['sum','count'])
            u=grouped['sum'].to_numpy()
            n=len(u)
            leave=(u.sum()-u)/(len(d)-grouped['count'].to_numpy())
            se=leave.std()*np.sqrt(n-1)
            avg=d[m].mean()
            err=t.ppf(.975,n-1)*se
            rng=np.random.default_rng(109)
            k=sum((abs(rng.choice([-1.,1.],(5000,n))@u)>=abs(u.sum())-1e-10).sum() for _ in range(20))
            out.append([tag,width,m,d.n.sum(),len(d),n,avg,avg-err,avg+err,leave.min(),leave.max(),(k+1)/100001])
    r=pd.DataFrame(out,columns='tag width metric variants blocks chromosomes mean low high loo_min loo_max flip_p'.split())
    r['holm']=multipletests(r.flip_p,method='holm')[1]
    r.to_csv(O/'shared.csv',index=False)
    print(r.query('width==2').round(5).to_string(index=False))
if __name__=='__main__':main()
