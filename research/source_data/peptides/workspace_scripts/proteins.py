from pathlib import Path
import pandas as pd,numpy as np,re,sys,json
b=Path(__file__).resolve().parent
a=b.parent/'dlk1_computational_audit'
d=b.parents[1]/'output/manuscripts/DLK1'
def save(t,name):t.to_csv(b/(name+'.tsv'),sep='\t',index=False)
from collections import defaultdict
rows=[]
for ac,n in [('Q09163',357),('P80370',355)]:
 r=next(r for r in json.loads((a/('kinome_'+ac+'.json')).read_bytes())['results'] if r['unp_residue_number']==n)
 for i,k in enumerate(r['kinases'][:7],1):
  enz=k['kinase_accession'];z=json.loads((b/(enz+'_0.json')).read_bytes())
  hits=z['results']
  scores=[max(w['kinase_score'] for w in p['sites']) for p in hits]
  assert scores==sorted(scores,reverse=True) and len(set(p['substrate_accession'] for p in hits))==len(hits)==1000
  match=[p for p in hits if p['substrate_accession']==ac]
  score=k['score'];within=bool(match)
  if within:
   assert any(w['residue_number']==n and w['kinase_score']==score for w in match[0]['sites'])
   assert max(w['kinase_score'] for w in match[0]['sites'])==score
  else:assert score<=scores[-1]
  rows.append([ac,n,i,k['kinase_name'],enz,score,z['total'],scores[-1],within,1+sum(x>score for x in scores),sum(x>=score for x in scores) if score>scores[-1] else None])
t=pd.DataFrame(rows,columns='protein site rank kinase enzyme score total boundary included best worst'.split())
save(t,'ranks');print(t.to_string(index=False))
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
out=[]
for k,(prot,junc,pos) in products.items():
 for mc in range(3):
  for i,j,seq in digest(prot,mc):
   group=[name for name,(p,_,_) in products.items() if norm(seq) in norm(p)]
   out.append([k,mc,i+1,j,seq,len(seq),bool(i<junc<j),bool(i<pos<=j),len(group),','.join(group),seq in peptides])
t=pd.DataFrame(out,columns='product missed start end peptide length spans site multiplicity matches observed'.split())
save(t,'digest')
z=t[t.spans&(t.missed==0)]
print(z[['product','peptide','length','multiplicity']].to_string(index=False))
print(t[t.site&(t.missed==0)].peptide.unique())
for mc in [0,1,2]:
 for mx in [30,40,60]:
  g=t[(t.missed<=mc)&(t.length.between(7,mx))&(t.multiplicity==1)]
  print(mc,mx,sorted(g['product'].unique()))
print('both',t[t.spans&t.site].shape)
assert all(all(w in p for w in peptides) for p,_,_ in products.values())
