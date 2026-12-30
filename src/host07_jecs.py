import gzip,collections,json
from pathlib import Path
O=Path('outputs/host07')
EU='data/processed/m2_gwas/kd_gcst90013537_usable_snps.csv'
K=set(b'rs1801274 rs28493229 rs2254546 rs4813003 rs2857151 rs2233152 rs3741596 rs9693589 rs879902807 rs4803352 rs12129787'.split())
def scan():
    counts=collections.Counter()
    with gzip.open('data/raw/host07/kawasaki_disease_cum_4y.gz','rb') as f, (O/'jp.tsv').open('wb') as g:
        header=next(f)
        assert header.split()[9]==b'P'
        g.write(header)
        for line in f:
            a=line.split()
            counts[a[0].decode()]+=1
            counts['N'+a[5].decode()]+=1
            counts['pos_diff']+=a[1]!=a[2].split(b':')[1:2][0] if b':' in a[2] else 0
            try:
                p=float(a[9])
                ok=float(a[10])>=.8 and .01<=float(a[11])<=.99
            except ValueError:
                counts['missing']+=1
                continue
            counts['qc']+=ok
            if p<.001 or a[12] in K:
                g.write(line)
    (O/'qc.json').write_text(json.dumps(counts,indent=1))
    ids={line.split()[12] for line in (O/'jp.tsv').open('rb')}-{b'.'}
    with open(EU,'rb') as f,(O/'eu.csv').open('wb') as g:
        g.write(next(f))
        for line in f:
            if line.partition(b',')[0] in ids:g.write(line)
if __name__=='__main__':scan()
