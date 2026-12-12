from pathlib import Path
import pandas as pd,numpy as np,re,sys,json
b=Path(__file__).resolve().parent
a=b.parent/'dlk1_computational_audit'
d=b.parents[1]/'output/manuscripts/DLK1'
def save(t,name):t.to_csv(b/(name+'.tsv'),sep='\t',index=False)
exec((a/'tail.py').read_text(encoding='utf-8-sig').split('data=[]')[0].replace('a=Path(__file__).resolve().parent',''))
products={'A':(base,0,357)}
for row in pd.read_table(a/'mouse_topology.tsv').itertuples():
 pos=690 if row.donor=='C' else 630
 products[row.donor+str(row.end_suffix).zfill(3)]=(translate(cds[:pos]+cds[pos+row.excised_nt:]),pos//3,row.S357_equivalent)
def digest(seq,mc):
 cuts=[0]+[m.end() for m in re.finditer(r'[KR](?!P)',seq)]+[len(seq)]
 for start,end in zip(cuts,cuts[mc+1:]):
  yield start,end,seq[start:end]
norm=lambda x:x.replace('I','L')
db=[]
for rec in re.split(r'(?m)^>',(a/'PXD045778.fasta').read_text())[1:]:
 lines=rec.splitlines()
 db.append((lines[0].split()[0],'GN=Dlk1 ' in lines[0],norm(''.join(lines[1:]))))
print(len(db))
rows=[]
for k,(prot,junc,pos) in products.items():
 if k=='A':continue
 for rule,pat in [('trypsin','[KR](?!P)'),('trypsin/P','[KR]'),('LysC','K'),('GluE','E'),('PheTyrTrp','[FYW]')]:
  cuts=[0]+[m.end() for m in re.finditer(pat,prot)]+[len(prot)]
  seq=next((prot[i:j] for i,j in zip(cuts,cuts[1:]) if i<junc<j),'')
  hits=[(i,u) for i,u,sq in db if seq and norm(seq) in sq]
  rows.append([k,rule,seq,len(seq),sum(norm(seq) in norm(p) for p,j,po in products.values()),sum(u for i,u in hits),sum(not u for i,u in hits),','.join(i.split('|')[1] for i,u in hits if u)])
z=pd.DataFrame(rows,columns='route rule sequence length multiplicity Dlk1 other ids'.split())
save(z,'database')
print(z.query("rule=='trypsin'")[['route','Dlk1','other','ids']])
print(z.pivot(index='route',columns='rule',values='length'))
print(z[z.length.between(7,30)&(z.multiplicity==1)].groupby('rule').size())
print('site', [i for i,u,p in db if norm('NLLLQYNSGEELAVNIIFPEK') in p])
