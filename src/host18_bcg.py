"""M9 extension. National tables, not patient-level data. Run from project root."""
from pathlib import Path
import numpy as np, pandas as pd,re
from scipy.stats import fisher_exact,chi2_contingency
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.proportion import confint_proportions_2indep
from statsmodels.stats.multitest import multipletests
out=Path('outputs/host18');out.mkdir(exist_ok=True)
old=Path('outputs/host10/w19.txt').read_text().split('\n')
new=Path('data/processed/m2_pdf_full/wave26.txt').read_text().translate({ord('㻜')+k:ord('0')+k for k in range(-10,10)}).split('\n')
def read(s,i):
 return [int(x) for x in s[i-1].replace(',','').split()[1:] if x.isdigit()]
def save(name,rows):pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
ages=['0–5m','6–11m','1y','2y','3y','4y','5y+']
A=np.array([read(old,i) for i in range(461,468)])
N=np.add.reduceat([read(old,i)[0] for i in range(318,337)],[0,2,4,8,10,12,13])
B=np.array([read(new,i) for i in range(1839,1851)])
assert A.sum(0).tolist()==[15524,7745] and N.sum()==20475
assert B.sum(0).tolist()==[28520,25340,1729,1451,25199,12141,13058]
assert np.all(B[:,0]==B[:,1:4].sum(1)) and np.all(B[:,4]==B[:,5:].sum(1))
B=np.add.reduceat(B,range(7),axis=0)
C=np.array([read(new,i) for i in range(1875,1889)])
assert C.sum(0).tolist()==[3728,812,2916,21466,11326,10140]
assert (C[:,[0,3]]==np.c_[C[:,1]+C[:,2],C[:,4]+C[:,5]]).all()
bands=['0–2m','3–5m','6–8m','9–11m','12–14m','15–17m','18–20m','21–23m','24–29m','30–35m','36–41m','42–47m','4y','5y+']
def compare(k,n,j,m):
 lo,hi=confint_proportions_2indep(k,n,j,m,method='newcomb')
 return dict(delta=k/n-j/m,low=lo,high=hi,p=fisher_exact([[k,n-k],[j,m-j]])[1])
rows=[]
for g,(n,j),tot,(all26,v,no,u,m,k,neg),(nr,solo,none,r,both,plain) in zip(ages,A,N,B,np.add.reduceat(C,[0,2,4,8,10,12,13],axis=0),strict=True):
 assert nr+r<=m and both+solo<=k
 rows.append(dict(age=g,N19=tot,v19=n,pos19=j,rate19=j/n,N26=all26,v26=v,unknown_history=u,checked26=m,pos26=k,rate26=k/m,red_only=solo,exclude_all_red_only=(k-solo)/(m-solo),missing_min=k/(v+u),missing_max=(k+v-m+u)/(v+u),**compare(k,m,j,n)))
df=pd.DataFrame(rows);df['holm']=multipletests(df.p,method='holm')[1];save('waves',df)
print(df[['age','rate19','rate26','delta','low','high','holm','exclude_all_red_only','missing_max']].round(5).to_string(index=False))
w=(df.v19+df.checked26)/40723
print('pooled weights',w@df.rate19,w@df.rate26)
rows=[];tabs=[]
for g,(nr,a,b,r,c,d) in zip(bands,C,strict=True):
 tabs.append(np.array([[c,d],[a,b]]))
 rows.append(dict(age=g,no_rash_n=nr,red_only=a,rash_n=r,both=c,no_rash_rate=a/nr,rash_rate=c/r,overall=(a+c)/(nr+r),**compare(c,r,a,nr)))
df=pd.DataFrame(rows);df['holm']=multipletests(df.p,method='holm')[1];save('rash',df)
print(df[['age','no_rash_rate','rash_rate','overall','delta','holm']].round(4).to_string(index=False))
for name,ss in [('all',tabs),('6-17',tabs[2:6]),('18-35',tabs[6:10]),('36+',tabs[10:])]:
 st=StratifiedTable(ss)
 print(name,st.oddsratio_pooled,st.oddsratio_pooled_confint(),st.test_equal_odds().pvalue)
for tag,sl in [('6-17',slice(2,6)),('18-35',slice(6,10)),('36+',slice(10,None))]:
 print(tag,C[sl].sum(0))
print('5+ heterogeneity',chi2_contingency(np.array([read(new,i)[5:] for i in range(1845,1851)]))[:2])
from scipy.stats import binomtest
print('age 4+ unknown last vaccination:',B[5:,4:6].sum(0))
print('4y rate CI',binomtest(200,2323).proportion_ci())
print('age 4+ rate CI',binomtest(373,5414).proportion_ci())
print('reference onset min days for 4th birthday and vaccine <1y',365*3)
print('wave 19 age 4+',A[5:].sum(0))
# Age-specific signs, not occurrence of KD. Correct for informative denominators.
q=pd.read_csv(out/'waves.csv')
q['all_kd19']=q.pos19/q.N19;q['all_kd26']=q.pos26/q.N26
q['fraction_with_history19']=q.v19/q.N19;q['fraction_with_history26']=q.v26/q.N26
save('denominators',q)
assert B[5:,4].sum()==5414 and B[5:,5].sum()==373
# SVG directly from observed counts
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1050" height="840" viewBox="0 0 1050 840"><rect width="100%" height="100%" fill="#f8f9f6"/><g font-family="PingFang SC,Microsoft YaHei,sans-serif" fill="#173348">']
def label(x,y,t,size=15,anchor='start',color='#173348',weight=400):
 svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{weight}">{t}</text>')
def line(x,y,X,Y,c,w=1):
 svg.append(f'<line x1="{x}" y1="{y}" x2="{X}" y2="{Y}" stroke="{c}" stroke-width="{w}"/>')
ink='#24466c';teal='#037967';orange='#ad4e24'
label(40,45,'川崎病患儿的卡介苗接种部位反应',29,weight=700)
label(40,75,'日本全国调查  ·  分母为有接种史且纳入各表分析的川崎病患儿，不能推算接种儿童的发病风险',16)
def panel(y,title,legend,labels,series):
 label(40,y,title,20,weight=600)
 for j,(arr,col) in enumerate(series):
  x=660+j*175;line(x,y-6,x+25,y-6,col,4);label(x+32,y,legend[j],15,color=col)
 for k in [0,25,50,75,100]:
  Y=y+247-k*2.05
  line(85,Y,1006,Y,'#d6dfde');label(73,Y+5,str(k)+'%',13,'end')
 for j,name in enumerate(labels):
  x=85+(j+.5)*921/len(labels)
  label(x,y+271,name,13,'middle')
  for h,(arr,col) in enumerate(series):
   X=x+(h-.5)*(29 if len(labels)==7 else 20);v=arr[j]*100
   line(X,y+247,X,y+247-v*2.05,col,22 if len(labels)==7 else 15)
   if len(labels)==7:label(X,y+238-v*2.05,f'{v:.1f}',12,'middle',col)
panel(126,'A   两次调查的年龄分布',['2005–06','2019–20'],['0–5月','6–11月','1岁','2岁','3岁','4岁','≥5岁'],[(q.rate19,ink),(q.rate26,teal)])
panel(464,'B   2019–20 年，按有无其他皮疹分层',['无其他皮疹','有其他皮疹'],[b.replace('m','月').replace('y','岁') for b in bands],[(df.no_rash_rate,orange),(df.rash_rate,teal)])
label(40,778,'年龄组宽度不同。第19轮记录接种部位变化，第26轮记录发红。B 图最小两组无其他皮疹者只有 5 人、23 人。',14)
label(40,806,'自治医科大学  ·  第19回表5、第26回表24–25   |   探索性复算   2026-12-29',14,color='#4e6874')
(out/'age.svg').write_text(''.join(svg)+'</g></svg>')
