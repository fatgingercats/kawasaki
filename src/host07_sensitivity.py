from host07_panel import *
from scipy.stats import t
g=group_map()
def geo(x):return np.exp(np.log(x).mean())
rows=[];coverage=[]
for start,Q in panel().groupby('start'):
 q=Q.set_index('code').sort_index()
 q['log_response']=np.log(q.coverage)
 q['log_child_py']=np.log(q.py)
 q['log_rate']=np.log(q.pooled)
 for name,idx in [('Okinawa',[47]),('Kinki7',g['Kinki7']),('high',g['jas_high']),('low',g['jas_low'])]:
  a=q.loc[idx]
  coverage.append([start,name,a.tfr.mean(),a.replied.sum(),a.eligible.sum(),1e5*a.cases.sum()/a.py.sum()])
 # Train on regions outside both tails and Okinawa or outside island alone.
 for sample,train in [('non_island',g['mainland']),('outside_tails',[i for i in g['mainland'] if i not in jas.index])]:
  for cov in [[],['log_response'],['tfr'],['log_response','tfr'],['log_response','tfr','log_child_py']]:
   X=add_constant(q[cov],has_constant='add')
   reg=OLS(q.log_rate.loc[train],X.loc[train]).fit()
   resid=q.log_rate-reg.predict(X)
   pred=reg.get_prediction(X.loc[[47]]).summary_frame().iloc[0]
   score=np.sqrt(((X.loc[train].values@reg.params.values-q.log_rate.loc[train].values)/(1-reg.get_influence().hat_matrix_diag))**2)
   rows.append([start,sample,'+'.join(cov) or 'constant',len(train),reg.rsquared,score.mean(),q.pooled.at[47],np.exp(pred['mean']),np.exp(pred.obs_ci_lower),np.exp(pred.obs_ci_upper),np.exp(resid.at[47]),np.exp(resid.loc[g['jas_high']].mean()-resid.loc[g['jas_low']].mean()),int(sum(q.tfr.loc[train]>=q.tfr.at[47]))])
r=pd.DataFrame(rows,columns='start training model n r2 loo_mae obs47 predict47 PI025 PI975 island_ratio tails_ratio tfr_support'.split())
r.to_csv(out/'models.csv',index=False);print(r.query("training=='outside_tails'").round(3).to_string(index=False))
c=pd.DataFrame(coverage,columns='start group mean_tfr replied eligible pooled_rate'.split());c.to_csv(out/'groups.csv',index=False);print(c.round(3))
