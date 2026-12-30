import pandas as pd
freq={'JPT':.831,'CHB':.685,'CEU':.491}
rates={'JPT':210.5,'CHB':83.2,'CEU':13.7}
rows=[]
for a,b in [('JPT','CEU'),('CHB','CEU'),('JPT','CHB')]:
 ratio=((1+.32*freq[a])/(1+.32*freq[b]))**2
 rows.append([a,b,rates[a]/rates[b],ratio,ratio*1.52**2])
d=pd.DataFrame(rows,columns='a b Hawaii_benchmark FCGR2A_proxy plus_ITPKC_extreme'.split())
print(d)
d.to_csv('outputs/host01/ratio.csv',index=False)
