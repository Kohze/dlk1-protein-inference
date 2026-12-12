from pathlib import Path
import re, json, pandas as pd,numpy as np,sys,hashlib
o=Path(__file__).resolve().parent
ac=o.parent/'inputs_raw'
v=o.parent/'dlk1_print2'
b=v.parent/'dlk1_extensions';a=v.parent/'dlk1_computational_audit'
d=o.parent/'inputs_local'
A=d/'Dlk1_donor_preference_print';B=d/'DLK1_peptide_coverage_print'
def save(t,name):t.to_csv(o/(name+'.tsv'),sep='\t',index=False)
s=d/'Dlk1_print/source_data'
f=d/'Dlk1_donor_acceptor_print/source_data'
e=d/'Dlk1_adipogenesis/source_data'
l=d/'Dlk1_distal_RNA/source_data'
sr=B/'source_data'
dgs=pd.read_table(sr/'digest.tsv')
dgs['key']=dgs.peptide.str.replace('I','L')
keys=set(dgs[dgs.length>=7].key)
seen=[]
with (o/'ap.txt').open() as g:
 for i,h in enumerate(g):
  assert h.startswith('>')
  p=next(g).strip();k=p.replace('I','L')
  if k in keys:
   q=dgs[dgs.key==k]
   seen.append([h.strip()[1:],p,','.join(sorted(q['product'].unique())),q.spans.any(),q.site.any(),q.observed.any()])
t=pd.DataFrame(seen,columns='accession peptide compatible junction site previous'.split());save(t,'atlas_matches')
print(i+1,t.to_string(index=False)[:1200])

