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

import requests
from scipy.spatial.distance import cdist
pdb=ac/'9D20.pdb'
if not pdb.exists():
 r=requests.get('https://files.rcsb.org/download/9D20.pdb',timeout=40);r.raise_for_status();pdb.write_bytes(r.content)
p=pdb.read_text().splitlines()
aa=dict(zip('ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCEQGHILKMFPSTWYV'))
def seq(n):
 u=json.loads((a/(n+'.json')).read_bytes())
 return u['sequence']['value'],[(j['location']['start']['value'],j['location']['end']['value'])for j in u['features']if j['type']=='Disulfide bond']
h,hb=seq('human');m,mb=seq('mouse')
pr={j.splitlines()[0]:''.join(j.splitlines()[1:]) for j in (B/'source_data/products.fa').read_text().split('>')if j}
assert [i for i,(l1,l2)in enumerate(zip(m,pr['A']),1) if l1!=l2]==[344,345]
m=pr['A']
atoms=pd.DataFrame([[z[21],int(z[22:26]),aa[z[17:20]],float(z[30:38]),float(z[38:46]),float(z[46:54])]for z in p if z.startswith('ATOM  ') and z[76:78].strip()!='H' and z[16]in ' A'],columns=['chain','pos','aa','x','y','z'])
out=[]
for dm,ar in [('B','A'),('D','E')]:
 seq1=''.join(aa[w] for s1 in p if s1.startswith('SEQRES') and s1[11]==dm for w in s1[19:].split())
 assert seq1==h[170:251]
 bonds=[tuple(int(z.split()[i]) for i in [4,7])for z in p if z.startswith('SSBOND') and z.split()[3]==dm]
 assert bonds==hb[-6:] and [(i+2,j+2)for i,j in bonds]==mb[-6:]
 z=atoms[atoms.chain==ar]
 for pos,at in atoms[atoms.chain==dm].groupby('pos'):
  assert at.aa.iloc[0]==h[pos-1]
  mat=cdist(at[['x','y','z']],z[['x','y','z']])
  out.append([dm,ar,pos,h[pos-1],pos+2,m[pos+1],np.min(mat),','.join(map(str,sorted(set(z.pos.values[np.where(mat<=4.5)[1]]))))])
t=pd.DataFrame(out,columns='ligand receptor human residue mouse ortholog distance contacts45'.split())
save(t,'contact_map')
print(t[t.distance<=5].pivot(index=['human','residue','mouse','ortholog'],columns='ligand',values='distance').round(2))
res=[]
for k,v1 in pr.items():
 delet=len(m)-len(v1)
 cut=next((i for i,(x,y) in enumerate(zip(m,v1))if x!=y),len(m))
 assert m[:cut]+m[cut+delet:]==v1
 gone=set(range(cut+1,cut+1+delet))
 disrupt=[str(i)+'-'+str(j) for i,j in mb[-3:] if (i in gone)!=(j in gone)]
 kept=sum(i not in gone and j not in gone for i,j in mb[-3:])
 for threshold in [3.5,4,4.5,5]:
  sets=[set(t[(t.ligand==dm)&(t.distance<=threshold)].mouse)for dm in 'BD']
  for label,calls in [('both',set.intersection(*sets)),('either',set.union(*sets))]:
   res.append([k,cut+1 if delet else None,cut+delet if delet else None,kept,','.join(disrupt),label,threshold,len(calls),len(calls-gone),','.join(map(str,sorted(calls&gone)))])
z=pd.DataFrame(res,columns='model first last complete_EGF6_pairs split_pairs rule angstrom contacts retained removed'.split())
save(z,'product_contacts')
print(z.query('model in ["A","C042","D042"] and angstrom==4.5').to_string(index=False))

