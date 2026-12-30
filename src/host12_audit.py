from host12 import *
def scenarios():
    a=matrix(63881)
    a=a[(a.phase=='Acute')&a.patient_id.isin(titles(73463))].reset_index(drop=True)
    assert len(a)==146
    d=pd.DataFrame(dict(r=(a.ivig=='Resistant')*1,aneur=(a.aneurysm=='Aneurysm')*1,dil=(a.aneurysm=='Dilated')*1,age=np.log2(a.age_month.astype(float)),sex=a.Sex.astype(float),day=a.doi.astype(float)))
    print(pd.crosstab(d.r,a.aneurysm))
    combos=[]
    for k in range(7):
        # literal 11/30 interpretation, exclude k dilated and 6-k normal
        for name,p,b,q,c in [('aneur_vs_rest',11,19,5,105),('dil_vs_normal',6-k,13+k,24,81),('aneur_vs_dil',11,6-k,5,24)]:
            z=fisher_exact([[p,b],[q,c]])
            combos.append([k,name,z.statistic,z.pvalue])
    pd.DataFrame(combos,columns=['omitted_dilated','test','OR','p']).to_csv(O/'omitted.csv',index=False)
    print(pd.DataFrame(combos).groupby(1)[[2,3]].agg(['min','max']))
    out=[]
    for name,sel,y in [('aneur_vs_normal',d.dil==0,'aneur'),('dil_vs_normal',d.aneur==0,'dil'),('aneur_vs_dil',d.dil+d.aneur>0,'aneur'),('aneur_vs_rest',d.r>=0,'aneur')]:
        u=d[sel]
        X=np.c_[np.ones(len(u)),u[['r','age','sex','day']]]
        b,se=firth(X,u[y].values)
        out.append([name,len(u),*np.exp(b[1]+np.array([0,-1.96,1.96])*se[1])])
    df=pd.DataFrame(out,columns='contrast n OR lo hi'.split())
    print(df)
    df.to_csv(O/'subset146.csv',index=False)
    bounds=[]
    for x in range(7):
        # discard 6 resistant records without assuming which outcomes
        f=fisher_exact([[11-x,19+x],[5,105]])
        bounds.append([x,11-x,f.statistic,f.pvalue])
    df=pd.DataFrame(bounds,columns='dropped_aneur remaining OR p'.split())
    print(df)
    df.to_csv(O/'bounds.csv',index=False)
if __name__=='__main__':scenarios()
