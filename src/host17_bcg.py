"""M9. Retrospective aggregate reanalysis. Run from project root."""
from pathlib import Path
from math import log,sqrt,exp,ceil
import csv
from scipy.stats import binomtest,fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable
import numpy as np
out=Path(__file__).resolve().parents[1]/'outputs/host17'
out.mkdir(exist_ok=True)
def write(name,fields,rows):
 with (out/(name+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(fields.split());w.writerows(rows)
def rate(k,n):
 l,h=binomtest(k,n).proportion_ci()
 return [k,n,k/n,l,h]
# Araki et al Table 2 and Table 5, do not silently repair totals
intervals=[('0-30',0,4),('31-60',8,8),('61-806',71,92),('807+',0,69)]
assert sum(n for _,k,n in intervals)==173 and sum(k for _,k,n in intervals)==79
write('interval','days positive n fraction low high',[[d,*rate(k,n)] for d,k,n in intervals])
pairs=[(7,0,32,1),(133,1,433,1),(632,0,927,0),(730,1,1019,0),(909,0,972,0),(990,0,1702,0),(1251,0,1526,0),(1688,0,1786,0)]
write('recurrence','first_interval first_positive second_interval second_positive',pairs)
print('paired ++ +- -+ --', [sum((b,d)==key for a,b,c,d in pairs) for key in [(1,1),(1,0),(0,1),(0,0)]])
# Loh et al. integer reconstruction from independently reported margins and rounding
sol=[]
for n in range(84,122):
 for k in range(7,n+1):
  if round(100*k/n,1)==69.7 and round(100*(119-k)/(279-n),1)==27.8 and round(100*k/(k+7),1)==90.8 and round(100*(119-k)/(121-k),1)==96.2:sol.append((n,k))
assert sol==[(99,69)],sol
def contrast(label,a,n,b,m):
 rr=(a/n)/(b/m);s=sqrt(1/a-1/n+1/b-1/m)
 return [label,a,n,b,m,rr,exp(log(rr)-1.96*s),exp(log(rr)+1.96*s),fisher_exact([[a,n-a],[b,m-b]])[1]]
sg=[('infant',69,99,139,7,22,37),('older',50,180,281,2,69,204),('total',119,279,420,9,91,241)]
rows=[];tables=[]
for g,a,n,N,b,m,M in sg:
 if g!='total':tables.append(np.array([[a,n-a],[b,m-b]]))
 rows.append([g,a,n,N,b,m,M,a/n,1-b/m,(a/n)/(b/m),((n-a)/n)/((m-b)/m),a/N,(a+N-n)/N,b/M,(b+M-m)/M,ceil(a*M/N-b)])
write('singapore','band kd_pos checkedKD totalKD control_pos checkedControl totalControl sensitivity specificity LRplus LRminus kd_min kd_max control_min control_max unchecked_control_positive_to_erase_if_unchecked_KD_all_negative',rows)
st=StratifiedTable(tables)
print('SG MH OR, 95%CI, homogeneity p',st.oddsratio_pooled,st.oddsratio_pooled_confint(),st.test_equal_odds().pvalue)
for w in [121/370,176/661]:
 a=w*69/99+(1-w)*50/180;b=w*7/22+(1-w)*2/69
 print('infant weight, KD, control, standardized ratio',w,a,b,a/b)
write('contrasts','comparison k1 n1 k0 n0 ratio lo hi Fisher_p',[contrast(*r) for r in [
 ('SG_exam_KD_vs_control',279,420,91,241),('SG_positive_KD_vs_control',119,279,9,91),
 ('SG_infant_vs_older_KD',69,99,50,180),('SG_infant_vs_older_control',7,22,2,69),
 ('JP_dilation',17,83,21,94),('JP_IVIG_resistant',26,83,35,94),('Mexico_aneurysm',37,97,111,302)]])
# Reverse-check unadjusted effect label under declared Taiwanese denominators.
choices=[]
for when,total,target in [('first',181,.33),('month',200,.38)]:
 for i in range(1,191):
  b=total-i
  if 0<b<197:
   rr=i/191/(b/197);od=i*(197-b)/((191-i)*b)
   for label,v in [('RR',rr),('OR',od)]:
    if round(v,2)==target:choices.append([when,label,i,b,rr,od])
write('taiwan_scenarios','endpoint compatible_metric hypothetical_red_events hypothetical_nonred_events crude_RR crude_OR',choices)
print('TW aggregate compatibility scenarios only',choices)
print('JP r implied pairwise VIF',1/(1-.999**2))
