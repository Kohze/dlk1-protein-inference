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
lib={}
for x in re.split(r'(?m)^>',(a/'PXD045778.fasta').read_text())[1:]:
 seq=''.join(x.splitlines()[1:]);lib[x.splitlines()[0]]=seq.replace('I','L')
assert len(lib)==55315
def seqs(f):return {x.splitlines()[0]:''.join(x.splitlines()[1:]).replace('I','L') for x in re.split(r'(?m)^>',f.read_text())[1:]}
df=pd.read_table(o/'atlas_matches.tsv')
m=seqs(B/'source_data/products.fa')
refs=seqs(B/'source_data/refseq.fa')
unip=seqs(B/'source_data/uniprot.fa')
out=[]
for r in df.itertuples():
 pep=r.peptide.replace('I','L');hits=[k for k,u in lib.items() if pep in u]
 mat=[k for k,u in m.items() if pep in u]
 pos=m['A'].index(pep)+1
 out.append([r.accession,r.peptide,pos,pos+len(pep)-1,len(mat),sum('GN=Dlk1 'in k for k in hits),sum('GN=Dlk1 'not in k for k in hits),','.join(k.split()[0]for k,u in refs.items() if pep in u),','.join(k.split('|')[1]for k,u in unip.items()if pep in u)])
z=pd.DataFrame(out,columns='id peptide start end model_hits Dlk1_hits other_hits RefSeq UniProt'.split());save(z,'atlas_specificity');print(z.iloc[:,:7].to_string(index=False))
print(z.query('model_hits==1')[['peptide','RefSeq','UniProt']].to_string(index=False))
for k in ['PXD045772','PXD045778']:
 path=ac/k
 n=sum(p.read_bytes().count(b'BEGIN IONS')for p in path.glob('*'))
 print(k,n)

