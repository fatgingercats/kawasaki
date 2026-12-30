from host12 import *
import re
from itertools import combinations
def arterial():
    meta={}
    for line in gzip.open(raw/'geo/GSE64486_family.soft.gz','rt'):
        if line.startswith('!Sample_title'):title=line.strip().split(' = ')[1]
        if line.startswith('!Sample_supplementary_file_1'):meta['X'+re.search(r'_(\d+X\d+)_',line)[1]]=title
    x=pd.read_csv(raw/'geo/GSE64486_GSE64486_expression_broad.txt.gz',sep='\t').groupby('Gene.Symbol')[list(meta)].mean().T
    assert x.shape[0]==15 and sum(v.startswith('KD') for v in meta.values())==8 and all(v.startswith('KD') for v in list(meta.values())[:8])
    return x
def run():
    x=arterial()
    m=matrix(63881)
    m.index=m.patient_id.str.replace('[AC]$','',regex=True)
    a=m[m.phase=='Acute']
    d=pd.DataFrame(dict(r=(a.ivig=='Resistant')*1,aneur=(a.aneurysm=='Aneurysm')*1,dil=(a.aneurysm=='Dilated')*1,age=np.log2(a.age_month.astype(float)),sex=a.Sex.astype(float),day=a.doi.astype(float)))
    common=set(x.columns[x.std()>0])&set(m.columns[9:][m.iloc[:,9:].std()>0])
    mat=np.full((6435,15),-1/7)
    for i,idx in enumerate(combinations(range(15),8)):mat[i,list(idx)]=1/8
    rows=[]
    for line in open(raw/'reactome/ReactomePathways.gmt'):
        name,path,*g=line.strip().split('\t')
        if path.split('-')[-1] not in '166658 877300 9020702 1059683 6798695 76002 983705 202403 844456 168898'.split():continue
        gl=sorted(set(g)&common)
        if len(gl)<4:continue
        def score(y):
            v=y[gl].rank(pct=True).mean(axis=1)
            return (v-v.mean())/v.std()
        u=score(x)
        delta=mat@u
        rows.append([name,path,len(gl),len(set(g)),'artery','KD',delta[0],np.mean(abs(delta)>=abs(delta[0])-1e-10)])
        z=score(m)
        za=z[m.phase=='Acute']
        zc=z[m.phase=='Convalescent']
        for phase,value in [('acute',za),('recovery',zc),('change',za-zc)]:
            f=sm.ols('v~r+aneur+dil+age+sex+day',d.assign(v=value).dropna()).fit(cov_type='HC3')
            for k in ['r','aneur','dil']:rows.append([name,path,len(gl),len(set(g)),phase,k,f.params[k],f.pvalues[k]])
    q=pd.DataFrame(rows,columns='path id used total phase term beta p'.split())
    q['q_all']=multipletests(q.p,method='fdr_bh')[1]
    q['q_panel']=q.groupby(q.phase=='artery').p.transform(lambda p:multipletests(p,method='fdr_bh')[1])
    q.to_csv(O/'paths.csv',index=False)
    print(q.query('phase=="artery"').round(4).to_string(index=False))
    print(q.query('phase!="artery"').nsmallest(4,'p').round(4).to_string(index=False))
if __name__=='__main__':run()
