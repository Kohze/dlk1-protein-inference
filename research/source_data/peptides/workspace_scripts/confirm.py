from pathlib import Path
import pandas as pd,numpy as np,re,sys,json
b=Path(__file__).resolve().parent
a=b.parent/'dlk1_computational_audit'
d=b.parents[1]/'output/manuscripts/DLK1'
def save(t,name):t.to_csv(b/(name+'.tsv'),sep='\t',index=False)
import requests, gzip, hashlib
name='20220524_Uniprot_MusMusculus_Refset_AA.fasta'
f=b/'PXD045772.fasta'
if not f.exists():
 t=requests.get('https://ftp.pride.ebi.ac.uk/pride/data/archive/2024/06/PXD045772/'+name,timeout=75);t.raise_for_status();f.write_bytes(t.content)
assert f.read_bytes()==(a/'PXD045778.fasta').read_bytes()
print(hashlib.sha256(f.read_bytes()).hexdigest())
for ac in ['PXD045772','PXD045778']:
 z=gzip.open(a/(ac+'.mzid.gz')).read()
 assert b'<Enzyme id="Trypsin" missedCleavages="2">' in z and name.encode() in z
 print(ac,len(re.findall(b'<PeptideSequence>',z)))
 for seq in pd.read_table(b/'database.tsv').query("rule=='trypsin'").sequence:
  assert seq.encode() not in z
 del z
