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

from sympy import Matrix
from itertools import combinations
r=pd.read_table(B/'source_data/incidence.tsv').set_index('key')
h=pd.read_table(B/'source_data/digest.tsv').query('length>=7').copy()
h['key']=h.peptide.str.replace('I','L')
u=pd.crosstab(h.key,h['product']).gt(0).astype(int).loc[:,r.columns]
obs=pd.read_table(B/'source_data/peptides.tsv').sequence.str.replace('I','L')
atlas=pd.read_table(o/'atlas_matches.tsv').peptide.str.replace('I','L')
hits=pd.read_table(o/'product_contacts.tsv').query('angstrom==4.5 and rule=="both"').set_index('model').loc[r.columns]
res=[]
vectors={i:[int(k.startswith(i))for k in r.columns]for i in ['A','C','D']}
vectors['lost_positions']=(hits.contacts-hits.retained).tolist()
vectors['complete_pairs']=hits.complete_EGF6_pairs.tolist()
vectors['split_pair']=hits.split_pairs.notna().astype(int).tolist()
vectors['shared_patch']=[1]*10
def classify(u1,name):
 base=Matrix(u1.values.tolist());null=base.nullspace()
 res.append([name,len(u1),10-len(null),*[all((Matrix([v1])*n)[0]==0 for n in null) for v1 in vectors.values()]])
for t,label in [(u.loc[obs],'adipocyte'),(u.loc[atlas],'atlas'),(r,'database'),(u,'full')]:classify(t,label)
w=Matrix.hstack(*Matrix(r.values.tolist()).nullspace())
print(r.columns,w)
missing=u.drop(r.index)
deficit=Matrix([vectors['C']])*w
t1=[]
for key,st in missing.iterrows():
 v1=Matrix([list(st)])*w
 t1.append([key,len(key),','.join(st[st==1].index),v1.rank(),Matrix.vstack(v1,deficit).rank()==v1.rank()])
z=pd.DataFrame(t1,columns='key length products gain identifies_C_vs_D'.split())
save(z,'class_restoration')
print(z.groupby(['products','identifies_C_vs_D']).length.agg(['min','size']))
if z.identifies_C_vs_D.any():
 k=z[z.identifies_C_vs_D].sort_values('length').iloc[0].key
 classify(pd.concat([r,missing.loc[[k]]]),'one extra')
t=pd.DataFrame(res,columns=['panel','peptides','rank',*vectors])
save(t,'class_rank');print(t.to_string(index=False))

pan=[]
for label,frame in [('reference',r),('observed',u.loc[obs]),('theory',u)]:
 for limit in [30,40,60,999]:
  x=frame[frame.index.str.len()<=limit];x=x.drop_duplicates()
  base=Matrix(x.values.tolist())
  goal=Matrix([vectors[k]for k in 'ACD'])
  best=[]
  missing=u[~u.index.isin(x.index)&(u.index.str.len()<=limit)]
  missing=missing.iloc[np.argsort(missing.index.str.len())].drop_duplicates()
  missing=missing[~missing.apply(lambda row:tuple(row)in set(map(tuple,x.values)),axis=1).astype(bool)] if len(missing) else missing
  for n in range(len(missing)+1):
   for j in combinations(range(len(missing)),n):
    aug=base if not n else Matrix.vstack(base,Matrix(missing.iloc[list(j)].values.tolist()))
    if all((goal*v1).is_zero_matrix for v1 in aug.nullspace()):
     best.append([n,sum(len(missing.index[ii])for ii in j),','.join(missing.index[ii]for ii in j)])
   if best:break
  pan.append([label,limit,base.rank(),len(best),*(min(best) if best else [None,None,''])])
z=pd.DataFrame(pan,columns='base max_length rank minimal_patterns added short_total peptide_keys'.split())
save(z,'class_minimum');print(z.iloc[:,:6].to_string(index=False))

