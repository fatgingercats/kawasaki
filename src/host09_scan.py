from pathlib import Path
from itertools import groupby
import gzip,csv
O=Path('outputs/host09')
def run():
    with gzip.open('outputs/host05/harmonized.csv.gz','rt') as f:
        pol={r['snp']:r['zb'] for r in csv.DictReader(f)}
    with open('data/processed/m2_gwas/kd_gcst90013537_usable_snps.csv') as e,gzip.open('data/raw/host07/kawasaki_disease_cum_4y.gz','rt') as j:
        next(j)
        next(e)
        eu=groupby(e,lambda l:int(l.split(',',2)[1]))
        n=0
        for ch,group in groupby(j,lambda l:l.split('\t',1)[0]):
            if ch=='chrX':continue
            c,lines=next(eu)
            assert ch=='chr'+str(c)
            table={}
            for l in lines:
                rs,_,pos,a,b,beta,se,_,p,_,_=l.split(',')
                n+=1
                if a+b in ('AG','GA','AC','CA','TC','CT','TG','GT'):
                    table[rs]=(int(float(pos)),a,b,float(beta),p) if rs not in table else None
            matches={}
            for l in group:
                r=l.split()
                rs=r[-1]
                v=table.get(rs)
                if not v:continue
                if rs in matches:
                    matches[rs]=None
                    continue
                matches[rs]=None
                pos,a,b,beta,p=v
                if int(r[1])!=pos or float(r[10])<.8 or not .01<=float(r[11])<=.99:continue
                if (r[4],r[3])==(a,b):sign=1
                elif (r[3],r[4])==(a,b):sign=-1
                else:continue
                matches[rs]=(pos,float(r[6])*sign,r[9],r[10],r[11],beta,p,pol.get(rs,''))
            with gzip.open(O/f'chr{c}.csv.gz','wt',compresslevel=1) as f:
                w=csv.writer(f)
                w.writerow(['pos','bj','pj','r2','af','be','pe','zp'])
                w.writerows(v for v in matches.values() if v)
            print(c,n,len(matches),flush=True)
        assert n==5767537 and next(eu,None) is None
if __name__=='__main__':run()
