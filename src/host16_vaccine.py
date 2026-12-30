"""Exploratory reanalysis. Aggregate inputs transcribed from published tables."""
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.stats import fisher_exact,binomtest,ttest_ind
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import confint_proportions_2indep
from host04_lib import matrix
out=Path(__file__).resolve().parents[1]/'outputs/host16';out.mkdir(exist_ok=True)
def save(name,rows):
 pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
# doi:10.1111/apa.15012 Table 1 and Results
yr=np.arange(1996,2017)
rates=np.array([[3.3,3.2,4.8,4.8,5,5.7,4.5,4.2,5.1,7.4,5.5,6.9,7.1,7.8,5.7,6,5.5,5,6,8.9,6.5],[9.1,6.7,7.2,11.8,12.7,12.2,8.5,8.5,13.7,17.7,12.5,14.4,13.9,16.8,10.9,9.9,9.9,8.3,9.7,17.2,11.1]])
save('finland_rates',dict(year=yr,under16=rates[0],under5=rates[1]))
res=[]
for g,y in zip(['under16','under5'],rates):
 for k in [3,5,10]:
  a=y[(yr>=2006-k)&(yr<2006)];b=y[(yr>2006)&(yr<=2006+k)]
  res.append([g,k,a.mean(),b.mean(),b.mean()-a.mean(),ttest_ind(a,b,equal_var=False).pvalue])
save('windows',pd.DataFrame(res,columns=['age','years_per_side','pre','post','difference','Welch_p']))
a,n,b,m=323,370,276,341
print('Finland before minus after',a/n-b/m,confint_proportions_2indep(a,n,b,m,method='newcomb'),fisher_exact([[a,n-a],[b,m-b]])[1])
# September 2006. Model rollout of newborn policy in the under-5 population.
ramp=np.clip((yr+.5-2006-8/12)/5,0,1)
for tag,mask in [('all',yr>0),('minus2005',yr!=2005),('minus2015',yr!=2015),('minusboth',~np.isin(yr,[2005,2015]))]:
 fit=sm.OLS(rates[1,mask],np.c_[np.ones(21),yr-2006,ramp][mask]).fit(cov_type='HAC',cov_kwds={'maxlags':1,'use_correction':True},use_t=True)
 print('ramp',tag,fit.params[-1],fit.conf_int()[-1])
# doi:10.3390/vaccines9080839 Tables 2 and 3
names=['PCV13','HBV','DPT-IPV','Hib','Rotavirus','BCG']
x=[]
for g,u,v,adj,p in zip(names,[92,89,75,93,64,48],[115,110,98,115,74,48],['0.98 (0.32-2.95)','0.78 (0.28-2.17)','0.39 (0.14-1.09)','1.19 (0.37-3.85)','1.32 (0.62-2.77)','0.58 (0.17-1.96)'],[.97,.64,.07,.77,.47,.38]):
 odds,pf=fisher_exact([[u,102-u],[v,139-v]])
 x.append(dict(vaccine=g,KD_of102=u,control_of139=v,crude_OR=odds,fisher_p=pf,published_adjusted=adj,published_p=p))
save('japan_case_control',x)
cross=[]
for days,case,control in [(7,[9,7,7,9,4,2],[9,6,5,8,2,3]),(28,[29,24,20,29,15,7],[33,27,30,33,23,17])]:
 for g,u,v in zip(names,case,control):
  cross.append(dict(vaccine=g,days=days,case=u,control=v,ratio=u/v))
save('japan_crossover',cross)
# BCG: enumerate possible discordant pairs, not raw paired data
pairs=[]
for i in range(8):
 p=binomtest(7-i,24-2*i).pvalue
 pairs.append(dict(both=i,case_only=7-i,control_only=17-i,paired_exact_p=p,bonferroni12=min(1,12*p)))
save('bcg_overlap',pairs)
print('BCG single dose scenario',pairs[0])
# GSE63881, use aggregate counts only
d=matrix(63881).query("phase=='Acute'").copy()
assert d.patient_id.nunique()==len(d)==171
d['band']=pd.cut(d.age_month.astype(float),[0,12,60,120,np.inf],right=False,labels=['infant','1-4','5-9','10+'])
d['day']=pd.cut(d.doi.astype(float),[0,4,7,np.inf],labels=['1-4','5-7','8+'])
t=pd.crosstab([d.band,d.day],d.aneurysm)
assert t.values.sum()==171
save('clinical',t.reset_index())
print(t.groupby(level=0,observed=True).sum())
# Timing specificity and trend dependence
r=[]
for year in range(2000,2009):
 for width in (1,3,5):
  e=np.clip((yr+.5-year-8/12)/width,0,1)
  for trend in ['flat','linear','quadratic','hinge']:
   time=yr-2006
   X=np.c_[np.ones(21),e]
   if trend!='flat':X=np.c_[X,time]
   if trend=='quadratic':X=np.c_[X,time*time]
   if trend=='hinge':X=np.c_[X,np.maximum(0,time-2/3)]
   f=sm.OLS(rates[1],X).fit(cov_type='HC3',use_t=True)
   r.append(dict(start=year,width=width,trend=trend,estimate=f.params[1],lo=f.conf_int()[1,0],hi=f.conf_int()[1,1],AIC=f.aic))
save('placebo',r)
print(pd.DataFrame(r).query("width==5 and (start==2006 or trend=='linear')").round(2).to_string(index=False))
# Marginal bounds for zero of six; no assumptions on dependence.
for field,n in [('KD_of102',102),('control_of139',139)]:
 c=[i[field] for i in x]
 print(field,'zero of six bounds',max(0,n-sum(c)),n-max(c))
assert np.allclose([x[-1]['crude_OR'],ramp[0],ramp[-1]],[91/54,0,1])
assert t.loc['10+'].values.sum()==7
