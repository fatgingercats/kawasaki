from host04_lib import *
from scipy.stats import wilcoxon,mannwhitneyu
from host03_modules import modules
S={l.split('\t')[1]:l.strip().split('\t')[2:] for l in open(raw/'reactome/ReactomePathways.gmt') if l.split('\t')[1] in ['R-HSA-210991','R-HSA-9942503','R-HSA-196757','R-HSA-202430','R-HSA-983695']}
rows=[]
def evaluate(label,x,left,right,paired=False):
 x=np.log1p(x.dropna(axis=1))
 x=x.loc[:,x.std()>0]
 z=(x-x.mean())/x.std()
 for k,gl in dict(S,**{g:[g] for g in genes+['BSG']}).items():
  ids=z.columns.intersection(gl)
  if len(ids)<len(gl)/2:continue
  s=z[ids].mean(axis=1)
  a=s.loc[left].values;b=s.loc[right].values
  if paired:p=wilcoxon(a,b).pvalue
  else:p=mannwhitneyu(a,b).pvalue
  rows.append([label,k,len(ids),len(a),len(b),np.mean(a)-np.mean(b),p])
d=pd.read_csv(next(raw.glob('geo/GSE325833*expression*gz')),sep='\t',low_memory=False)
x=d.groupby('gene_name')[d.filter(regex='^FPKM').columns].mean().T
evaluate('325833_PBMC_KD_vs_HC',x,x.index.str.startswith('FPKM.K'),x.index.str.startswith('FPKM.N'))
d=pd.read_csv(next(raw.glob('geo/GSE237851*csv.gz')),low_memory=False)
x=d.groupby('gene name')[d.filter(regex='_FPKM$').columns].mean().T
left=[k for k in x.index if 'A_' in k]
evaluate('237851_CAL_acute_vs_subacute',x,left,[k.replace('A_','B_') for k in left],True)
d=pd.read_csv(next(raw.glob('geo/GSE345987*FPKM*txt.gz')),sep='\t',index_col=0)
evaluate('345987_neutrophils_pre_vs_post',d.groupby(level=0).mean().T,['pre-IVIG'+str(i) for i in range(1,6)],['post-IVIG'+str(i) for i in range(1,6)],True)
d=pd.DataFrame(rows,columns='contrast target coverage n1 n2 difference p'.split())
d['q']=multipletests(d.p,method='fdr_bh')[1]
print(d.round(4).to_string(index=False));d.to_csv(out/'external.csv',index=False)
