import pandas as pd,numpy as np
from scipy.stats import binomtest,norm
from statsmodels.stats.multitest import multipletests
from host07_jecs import O,K
def jp(path):
    x=pd.read_csv(O/path,sep='\t').rename(columns={'#CHROM':'chr'})
    x['chrom']=pd.to_numeric(x.chr.str[3:],errors='coerce')
    return x.loc[(x.R2>=.8)&x.AF.between(.01,.99)].copy()
def align(j,e):
    d=j.drop_duplicates('RSID',keep=False).merge(e.drop_duplicates('snp',keep=False),left_on='RSID',right_on='snp',suffixes=('','_e'))
    s=(d.ALT==d.effect_allele)&(d.REF==d.other_allele)
    r=(d.REF==d.effect_allele)&(d.ALT==d.other_allele)
    d['agree']=np.sign(d.BETA*d.beta)*np.where(s,1,-1)
    d['pal']=(d.REF+d.ALT).isin(['AT','TA','CG','GC'])
    return d[(s|r)&(d.POS==d.pos)&(d.chrom==d.chrom_e)&(d.REF.str.len()==1)&(d.ALT.str.len()==1)&d.RSID.str.startswith('rs')].copy()
def leads(d,p,gap):
    ids=[]
    for _,x in d.sort_values(p).groupby('chrom'):
        pos=[]
        for i,v in x.POS.items():
            if all(abs(t-v)>gap for t in pos):
                ids.append(i)
                pos.append(v)
    return d.loc[ids].sort_values(p).copy()
def run():
    j=jp('jp.tsv')
    j[j.P<5e-8].sort_values('P').to_csv(O/'significant.csv',index=False)
    w=jp('windows.tsv')
    m=w.loc[w.groupby('gene').P.idxmin(),['gene','RSID','POS','P','R2']].copy()
    m['count']=m.gene.map(w.gene.value_counts())
    m['bonf']=(m.P*len(w)).clip(upper=1)
    m.to_csv(O/'window_min.csv',index=False)
    print(m)
    rows=[]
    for tag,x,y,p,q in [('jp',j,'eu.csv','P','pval'),('eu',jp('jp_rep.tsv'),'eu_discovery.csv','pval','P')]:
        d=align(x,pd.read_csv(O/y))
        if tag=='jp':
            k=j[j.RSID.isin([v.decode() for v in K])].merge(d[['RSID','pval','pal','agree']],how='left')
            k['holm']=multipletests(k.P,method='holm')[1]
            k.to_csv(O/'markers.csv',index=False)
        for gap in [1000000,2000000]:
            a=leads(d.loc[(~d.pal)&(d[p]<.001)],p,gap)
            a['holm']=multipletests(a[q],method='holm')[1]
            if gap==1000000:
                a.to_csv(O/(tag+'_leads.csv'),index=False)
                print(tag,len(d),a.loc[a.holm<.05,['RSID','P','pval','agree','holm']])
            for drop in [False,True]:
                b=a[~a.chrom.isin([1,6,8,19,20])] if drop else a
                n=len(b)
                hit=(b[q]<.05).sum()
                same=(b.agree==1).sum()
                z=np.sign(b.agree)*norm.isf(b[q]/2)
                sums=z.groupby(b.chrom).sum().values
                rng=np.random.default_rng(712)
                null=rng.choice([-1,1],(50000,len(sums)))@sums
                rows.append([tag,gap,drop,n,hit,binomtest(hit,n,.05,alternative='greater').pvalue,same,binomtest(same,n).pvalue,z.mean(),(1+(abs(null)>=abs(sums.sum())-1e-9).sum())/50001])
    out=pd.DataFrame(rows,columns=['discovery','gap','omit5chr','n','nominal','enrich_p','same','sign_p','mean_z','flip_p'])
    out.to_csv(O/'comparison.csv',index=False)
    print(out.round(4).to_string(index=False))
if __name__=='__main__':run()

if __name__=='__main__':
    both=pd.concat([pd.read_csv(O/(tag+'_leads.csv')).assign(discovery=tag) for tag in ['jp','eu']],ignore_index=True)
    both['validation_p']=both.pval.where(both.discovery=='jp',both.P)
    both['both_holm']=multipletests(both.validation_p,method='holm')[1]
    both.sort_values('validation_p').to_csv(O/'both.csv',index=False)
