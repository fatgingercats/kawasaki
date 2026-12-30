from pathlib import Path
import pypdf,unicodedata as u
root=Path('data/raw/m1_discovery/jichi/files')
for n in range(16,26):
    f=next(root.glob(f'*{n}*report*.pdf' if n<25 else 'e2e27*.pdf'))
    doc=pypdf.PdfReader(f)
    with open(f'outputs/host10/w{n}.txt','w') as out:
        for i,p in enumerate(doc.pages[:36]):
            t=u.normalize('NFKC',p.extract_text().translate({ord('㻜')+k:ord('0')+k for k in range(-12,10)}))
            print('PAGE',i+1,t,sep='\n',file=out)
    print(n,f,flush=True)
