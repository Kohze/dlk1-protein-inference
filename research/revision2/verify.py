import pandas as pd,numpy as np
from itertools import combinations
from math import comb
from pathlib import Path
import os
os.chdir(Path(__file__).parent)
src=Path('../source_data/peptides/source_data')
d=pd.read_table(src/'digest.tsv').query('length>=7').copy()
d['key']=d.peptide.str.replace('I','L')
x=pd.crosstab(d.key,d['product']).clip(upper=1)
r=pd.read_table(src/'incidence.tsv').set_index('key')
a=x.loc[r.index,r.columns]
assert x.shape==(123,10) and a.equals(r)
b=x.drop(r.index)[r.columns]
assert set(b.index)==set(pd.read_table(src/'filter_trypsin.tsv').query('present==0').key)
assert np.all(b.sum(axis=1)==1)
types=['C042','D042','D045','C195']
assert (b[types].sum()==6).all() and np.linalg.matrix_rank(a)==8
assert a[['C042','D042','D045']].nunique(axis=1).max()==1
b=b.assign(kind=b.idxmax(axis=1),length=b.index.str.len()).sort_values(['kind','length'])
b.to_csv('omitted.csv')
B=b[r.columns].values
def score(ids):
 h=np.vstack([a.values,B[list(ids)]])
 targets=np.array([[c.startswith(s) for c in r.columns] for s in 'ACD'],int)
 rank=np.linalg.matrix_rank(h)
 return rank,int(np.linalg.matrix_rank(np.vstack([h,targets]))==rank)
rows=[]
for k in range(25):
 n=comb(24,k);f=n-3*comb(12,k)+2*comb(6,k);g=n-2*comb(12,k)+comb(6,k)
 if k<=3:
  vals=np.array([score(ix) for ix in combinations(range(24),k)])
  assert sum(vals[:,0]==10)==f and sum(vals[:,1])==g
 rows.append([k,n,g,f,g/n,f/n])
pd.DataFrame(rows,columns='k subsets classes products classFraction productFraction'.split()).to_csv('coverage.csv',index=False)
out=[]
for run in range(3):
 for label,counts in [('segregated',[6*int(i==run) for i in range(3)]+[2]),('balanced',[2]*4)]:
  indices=[]
  for t,n in zip(types,counts):
   start=0 if n==6 else 2*run
   indices.extend(np.flatnonzero(b.kind==t)[start:start+n])
  rank,ok=score(indices)
  assert len(indices)==8 and rank==(9 if label=='segregated' else 10)
  out.append([label,run+1,*counts,rank,ok,','.join(str(i) for i in indices)])
pd.DataFrame(out,columns=['schedule','run',*types,'rank','recoverClasses','zeroBasedRows']).to_csv('schedule.csv',index=False)

