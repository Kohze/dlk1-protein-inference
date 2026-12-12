"""Verify the identification bounds independently from the packaged products and search-space matches."""
import pandas as pd,numpy as np,re
from pathlib import Path
from sympy import Matrix
root=Path(__file__).parent/'source_data'
def read(n):return pd.read_table(root/(n+'.tsv'))
seq={r.splitlines()[0]:''.join(r.splitlines()[1:]).replace('I','L') for r in (root/'products.fa').read_text().split('>')[1:]}
assert len(seq)==10
obs=read('peptides')
assert len(obs)==6 and all(all(s.replace('I','L') in p for p in seq.values()) for s in obs.sequence)
assert all('NLLLQYNSGEELAVNIIFPEK'.replace('I','L') in p for p in seq.values())
digest={}
for name,p in seq.items():
 cuts=[0]+[j+1 for j,t in enumerate(p) if t in 'KR' and p[j+1:j+2]!='P' and j+1<len(p)]+[len(p)]
 for missed in (0,1,2):
  for i,j in zip(cuts,cuts[missed+1:]):
   digest.setdefault(p[i:j],{})[name]=min(missed,digest.get(p[i:j],{}).get(name,3))
db=set(read('incidence').key)
for r in read('rank_bound').itertuples():
 allowed=[pep for pep,g in digest.items() if 7<=len(pep)<=r.max and min(g.values())<=r.missed and (r.basis=='model' or pep in db)]
 assert len(allowed)==r.peptides
 M=Matrix([[int(digest[p].get(k,4)<=r.missed) for k in seq] for p in allowed])
 N=Matrix([[int(p in x) for x in seq.values()] for p in allowed])
 assert M.rank()==r.enzymatic_rank and N.rank()==r.rank
 if r.missed==2 and r.max==999 and r.basis=='database':
  for T in (M,N):
   for k in ('D042','D045'):assert T[:,list(seq).index(k)]==T[:,list(seq).index('C042')]
print('Verified all 16 digest settings, both rank definitions, the identical columns and all six shared peptides.')
