from host07_jecs import O,EU
import gzip
windows={'chr7':('ELN',74028173,74069907),'chr14':('FBLN5',91869411,91947694),'chr11':('NOX4',89324353,89589557),'chr3':('SKIL',170357678,170396849),'chr20':('PROCR',35171096,35216259),'chr6':('NT5E',85450083,85495784)}
with open(EU,'rb') as f,(O/'eu_discovery.csv').open('wb') as g:
    g.write(next(f))
    ids=set()
    for line in f:
        a=line.split(b',')
        if float(a[8])<.001:
            g.write(line)
            ids.add(a[0])
w={k.encode():v for k,v in windows.items()}
with gzip.open('data/raw/host07/kawasaki_disease_cum_4y.gz','rb') as f,(O/'jp_rep.tsv').open('wb') as g,(O/'windows.tsv').open('wb') as h:
    header=next(f)
    g.write(header)
    h.write(b'gene\t'+header)
    for line in f:
        a=line.split()
        if a[12] in ids:g.write(line)
        if a[0] in w:
            gene,l,r=w[a[0]]
            if l-50000<=int(a[1])<=r+50000:h.write(gene.encode()+b'\t'+line)
