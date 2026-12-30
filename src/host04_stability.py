from host04_lib import *
from host03_modules import modules
meta={}
for l in gzip.open(raw/'geo/GSE64486_family.soft.gz','rt'):
 if l.startswith('!Sample_title'):title=l.strip().split(' = ')[1]
 if l.startswith('!Sample_supplementary_file_1'):meta['X'+re.search(r'_(\d+X\d+)_',l)[1]]=title
x=pd.read_csv(raw/'geo/GSE64486_GSE64486_expression_broad.txt.gz',sep='\t').groupby('Gene.Symbol')[list(meta)].mean().T
sp=paths(x)
deletions=set(' '.join(modules.values()).split())|{g for g in x if g.startswith(('IGH','IGK','IGL','HLA-','TRAV','TRBV','TRBC','TRAC','CD3'))}
sp2=paths(x.drop(columns=list(deletions),errors='ignore'))
x['kd']=[int(t.startswith('KD')) for t in meta.values()]
x['Tscore']=x[modules['T'].split()].rank(pct=True).mean(axis=1)
x['Bscore']=x[modules['B'].split()].rank(pct=True).mean(axis=1)
x['batch']=x.index.str.split('X').str[1]
rows=[]
for id,s in [('202430',sp),('983695',sp),('9942503',sp2),('196757',sp2),('210991',sp)]:
 x['score']=s.filter(regex='^R-HSA-'+id+' ').iloc[:,0]
 for cov in ['1','PTPRC','Tscore','Bscore','C(batch)','C(batch)+PTPRC']:
  form='score ~ kd+'+cov
  fit=sm.ols(form,x).fit()
  A=fit.model.exog;y=fit.model.endog
  k=fit.model.exog_names.index('kd')
  loo=[np.linalg.lstsq(np.delete(A,i,0),np.delete(y,i),rcond=None)[0][k] for i in range(15)]
  rows.append([id,cov,fit.params.kd,fit.pvalues.kd,min(loo),max(loo)])
d=pd.DataFrame(rows,columns='path cov beta p min max'.split())
d.to_csv(out/'stability.csv',index=False)
print(d.round(4))
