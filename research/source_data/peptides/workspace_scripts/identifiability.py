from pathlib import Path
import pandas as pd,numpy as np,re,sys,json
b=Path(__file__).resolve().parent
a=b.parent/'dlk1_computational_audit'
d=b.parents[1]/'output/manuscripts/DLK1'
def save(t,name):t.to_csv(b/(name+'.tsv'),sep='\t',index=False)
from itertools import product
from sympy import Matrix
t=pd.read_table(b/'digest.tsv')
names=t['product'].drop_duplicates().to_list()
def ranks(q):
 return Matrix([[int(k in row.split(',')) for k in names] for row in q.matches.unique()]).rank()
db='#'.join(''.join(rec.splitlines()[1:]) for rec in re.split(r'(?m)^>',(a/'PXD045778.fasta').read_text())[1:]).replace('I','L')
t['represented']=[p.replace('I','L') in db for p in t.peptide]
obs=t[t.observed]
print('observed',obs.peptide.nunique(),ranks(obs))
out=[]
for mc,mx in product([0,2],[30,40,60,999]):
 g=t[t.missed.le(mc)&t.length.between(7,mx)];h=g[g.represented]
 for label,u in [('model',g),('database',h)]:
  out.append([mc,mx,label,u.peptide.nunique(),int(ranks(u)),','.join(sorted(u.loc[u.multiplicity.eq(1),'product'].unique()))])
v=pd.DataFrame(out,columns='missed max basis peptides rank unique_products'.split())
save(v,'rank_bound');print(v.to_string(index=False))


print(names)
print([list(row) for row in Matrix([[int(k in row.split(',')) for k in names] for row in h.matches.unique()]).nullspace()])
print(h[h.length<=30].matches.unique())

v["enzymatic_rank"]=0
for mc in [0,2]:
 for mx in [30,40,60,999]:
  g=t[t.missed.le(mc)&t.length.between(7,mx)].copy()
  g['key']=g.peptide.str.replace('I','L')
  for lab,u in [('model',g),('database',g[g.represented])]:
   mat=pd.crosstab(u.key,u['product']).reindex(columns=names,fill_value=0).gt(0).astype(int)
   rank=int(Matrix(mat.to_numpy()).rank())
   v.loc[(v.missed==mc)&(v['max']==mx)&(v.basis==lab),'enzymatic_rank']=rank
   print(mc,mx,lab,rank,v[(v.missed==mc)&(v['max']==mx)&(v.basis==lab)]['rank'].iloc[0])
   if mc==2 and mx==999 and lab=='database':
    print('equal',mat[['C042','D042','D045']].nunique(axis=1).max())
    save(mat.reset_index(),'incidence')

save(v,'rank_bound')
