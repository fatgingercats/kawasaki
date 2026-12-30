from host12_paths import *
def exact(v,n):
    delta=v[:n].mean()-v[n:].mean()
    shifts=np.array([(sum(v[list(ix)])*len(v)-v.sum()*n)/n/(len(v)-n) for ix in combinations(range(len(v)),n)])
    return delta,(abs(shifts)>=abs(delta)-1e-9).mean()
def run():
    x=arterial()
    gmt={t[1]:set(t[2:]) for t in (line.strip().split('\t') for line in open(raw/'reactome/ReactomePathways.gmt'))}
    gamma=gmt['R-HSA-877300']
    alpha=gmt['R-HSA-909733']
    noshared={g for g in gamma-alpha if not g.startswith('HLA-')}
    rows=[]
    def score(genes):
        used=sorted(genes&set(x.columns[x.std()>0]))
        s=x[used].rank(pct=True).mean(axis=1)
        return ((s-s.mean())/s.std()).values,len(used)
    v,_=score(set('PTPRC LST1 TYROBP CD3D CD3E CD79A MS4A1 CD14 FCGR3B'.split())-gamma-alpha)
    for key,gl in [('II',gamma),('I',alpha),('overlap',gamma&alpha),('II_noHLA_noI',noshared)]:
        y,k=score(gl)
        for h,j in [('all',list(range(8))),('treated',list(range(4,8))),('untreated',list(range(4)))]:
            t=y[j+list(range(8,15))]
            rows.append([key,k,h,*exact(t,len(j))])
        res=y-v*(y@v)/(v@v)
        rows.append([key,k,'leukocyte_residual_descriptive',*exact(res,8)])
    z=pd.DataFrame(rows,columns='set measured comparison delta p'.split())
    z.to_csv(O/'wall.csv',index=False)
    print(z.round(4).to_string(index=False))
if __name__=='__main__':run()
