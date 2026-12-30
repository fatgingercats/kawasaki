"""Exploratory audit from project root. No remote inputs needed."""
import gzip,csv
from pathlib import Path
import pandas as pd,numpy as np,pypdf
from scipy.stats import mannwhitneyu,fisher_exact
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as sm
out=Path('outputs/audit03')
out.mkdir(exist_ok=True)
tab=Path('outputs/tables')
def save(name,x):
    x.to_csv(out/(name+'.csv'),index=False)
    print(name,x.round(4).to_string(index=False))
registry=pd.read_csv(tab/'m1_jichi_survey_files.csv').set_index('text')
a=pd.read_csv(tab/'m4_age_incidence_2019_2024_complete.csv')
a=a[a.age_group.isin([str(i)+'歳' for i in range(5)])].copy()
a['age']=a.age_group.str[0].astype(int)
records=[]
for wave in [23,24,25]:
    f=Path(registry.loc[f'第{wave}回川崎病全国調査成績','raw_path']).name
    page=pypdf.PdfReader('data/raw/m1_discovery/jichi/files/'+f).pages[10]
    lines=page.extract_text().translate({ord('㻜')+k:ord('0')+k for k in range(-5,10)}).replace(',','').splitlines()
    z=np.array([[float(v) for v in l.split()[-12:]] for l in lines if len(l.split())==13][:14])
    assert z.shape==(14,12) and np.all(z[:,0]==z[:,4]+z[:,8])
    for shift,col in enumerate([4,8]):
        assert (z[:,col]==z[:,col+2]+z[:,col+3]).all()
        for age,(start,end) in enumerate([(1,5),(5,9),(9,11),(11,13),(13,14)]):
            records.append([2013+2*(wave-23)+shift,age,z[start:end,col].sum(),z[start:end,col+1].mean()])
cols=['year','age','cases_total','incidence_total']
allages=pd.concat([pd.DataFrame(records,columns=cols),a[cols]])
assert len(allages)==60
allages.to_csv(out/'annual.csv',index=False)
rate=allages.pivot(index='year',columns='age',values='incidence_total')
print(rate.round(1))
rows=[]
for start in range(2013,2021):
    obs=np.array([rate.loc[start+i,i] for i in range(5)])
    for base in [2013,2015,2017,2018,2019]:
        exp=rate.loc[base:2019].mean().values
        rows.append([start,base,obs.sum(),exp.sum(),obs.sum()/exp.sum(),(obs-exp)[:3].sum(),(obs-exp)[3:].sum()])
rat=pd.DataFrame(rows,columns='start baseline_start observed reference ratio early late'.split())
rat.to_csv(out/'diagonals.csv',index=False)
print(rat[rat.start>=2019].round(3))
print('post relative to 2013-19',rate.loc[2023:].mean()/rate.loc[:2019].mean())
# Korean Table 1, https://doi.org/10.3389/fped.2024.1307931
kr=np.array([[1255,3434],[1215,3962],[1262,4181],[1272,3950],[1212,3712],[1132,3437],[1191,3587],[965,3362],[765,1666]])
jp=allages.pivot(index='year',columns='age',values='cases_total').loc[2013:2020]
rows=[]
for country,counts in [('Korea',kr),('Japan',np.c_[jp[0],jp.loc[:,1:].sum(axis=1)])]:
    for n in [1,3,6]:
        x=counts[-1];y=counts[-1-n:-1].sum(axis=0)
        odds,p=fisher_exact([x,y])
        rows.append([country,n,*x,*y,*(n*x/y-1),odds,p])
save('international',pd.DataFrame(rows,columns='country years infant20 older20 infant_base older_base change0 change14 infant_OR p'.split()))
# GSE68004 external disease contrasts
meta={}
for r in csv.reader(gzip.open('data/raw/m3_omics/geo/GSE68004_series_matrix.txt.gz','rt'),delimiter='\t'):
    if not r:continue
    if r[0]=='!Sample_geo_accession':ids=r[1:]
    if r[0]=='!Sample_characteristics_ch1':meta[r[1].split(': ')[0]]=[v.split(': ',1)[-1] for v in r[1:]]
    if r[0]=='!series_matrix_table_begin':break
s=pd.read_csv(tab/'m3_host_pathway_scores_and_subtypes.csv')
m=pd.DataFrame(meta,index=ids).join(s[s.accession=='GSE68004'].pivot(index='sample',columns='axis',values='score'))
m['age']=pd.to_numeric(m['age (mos.)'],errors='coerce')
m['group']=m['final condition'].replace({'GAS/SF':'GAS','cKD':'KD','inKD':'KD'})
assert len(m)==162 and m.il1.notna().all()
rows=[]
for c in ['HAdV','GAS','healthy']:
    b=m[m.group.isin(['KD',c])].copy()
    b['kd']=(b.group=='KD').astype(int)
    for axis in ['il1','neutrophil','ifn_type_i','fcg_receptor']:
        x=b[axis][b.kd==1];y=b[axis][b.kd==0]
        u,p=mannwhitneyu(x,y)
        fit=sm.ols(axis+' ~ kd + np.log1p(age) + C(gender)',b).fit(cov_type='HC3')
        rows.append([c,axis,len(x),len(y),u/len(x)/len(y),p,fit.nobs,fit.params.kd,fit.pvalues.kd])
df=pd.DataFrame(rows,columns='control axis KD n auc p adjusted_n beta adjusted_p'.split())
for col in ['p','adjusted_p']:df[col+'_BH']=multipletests(df[col],method='fdr_bh')[1]
save('external',df)
# Equal person-time per Lexis triangle is an assumption, not identifiable.
rows=[]
for year in range(2013,2020):
    for weight in [.25,.5,.75]:
        v=np.array([rate.loc[year+i,i]*weight+rate.loc[year+i+1,i]*(1-weight) for i in range(5)])
        rows.append([year,weight,v.sum(),v.sum()/rate.loc[:2019].mean().sum()])
save('birth_proxy',pd.DataFrame(rows,columns=['birth','first_weight','sum','relative']))
# Evidence check in native association file, no reconstructed coefficients
genes={'rs1801274':'FCGR2A','rs28493229':'ITPKC','rs2233152':'MIA/RAB4B','rs2254546':'FAM167A-BLK','rs2857151':'HLA','rs4813003':'CD40'}
hits={}
with gzip.open('data/raw/m2_gwas/files/GCST90013537.h.tsv.gz','rt') as fh:
    for line in fh:
        key=line.split('\t',2)[1]
        if key in genes:
            assert key not in hits
            hits[key]=float(line.split('\t')[16])
g=pd.DataFrame([[key,name,hits.get(key,np.nan)] for key,name in genes.items()],columns=['rs','region','raw_p'])
g.to_csv(out/'genetics.csv',index=False)
print(g)
rows=[]
for geo,groups in [('GSE68004',['HAdV','GAS']),('GSE73461',['Definite Viral','Definite Bacterial']),('GSE255555',['viral_infection','bacterial_infection'])]:
    if geo=='GSE68004':t=m.copy()
    else:
        t=pd.read_csv('outputs/audit02/'+geo+'.csv',index_col=0).join(s[(s.accession==geo)&(s.axis=='fcg_receptor')].set_index('sample').score.rename('fcg_receptor'))
    for group in groups:
        b=t[t.group.isin(['KD',group])].copy()
        b['kd']=(b.group=='KD').astype(int)
        x=b.fcg_receptor[b.kd==1];y=b.fcg_receptor[b.kd==0]
        u,p=mannwhitneyu(x,y)
        if geo=='GSE255555':b=b[b.groupby('site').kd.transform('nunique')==2]
        cov={'GSE68004':'np.log1p(age)+C(gender)','GSE73461':'C(gender)','GSE255555':'C(site)'}[geo]
        fit=sm.ols('fcg_receptor ~ kd + neutrophil + '+cov,b).fit(cov_type='HC3')
        rows.append([geo,group,u/len(x)/len(y),p,fit.nobs,fit.params.kd,fit.pvalues.kd])
d=pd.DataFrame(rows,columns='geo group AUC p n_adj kd_beta p_adj'.split())
for k in ['p','p_adj']:d[k+'_BH']=multipletests(d[k],method='fdr_bh')[1]
save('fcg',d)
