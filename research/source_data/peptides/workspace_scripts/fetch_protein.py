from pathlib import Path
import re, json, pandas as pd,numpy as np,sys,hashlib
v=Path(__file__).resolve().parent
b=v.parent/'dlk1_extensions';a=v.parent/'dlk1_computational_audit'
d=v.parents[1]/'output/manuscripts/DLK1'
A=d/'Dlk1_donor_preference_print';B=d/'DLK1_peptide_coverage_print'
def save(t,name):t.to_csv(v/(name+'.tsv'),sep='\t',index=False)
import requests
for k,url,params in [('uniprot','https://rest.uniprot.org/uniprotkb/search',dict(query='(organism_id:10090) AND (gene_exact:dlk1)',format='fasta',size=500,includeIsoform='true')),('refseq','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',dict(term='Dlk1[gene] AND Mus musculus[orgn] AND srcdb_refseq[PROP]',db='protein',retmode='json',retmax=100))]:
 try:
  r=requests.get(url,params=params,timeout=22)
  print(k,r.status_code,len(r.content),r.text[:170])
  r.raise_for_status()
  if k=='refseq':
   ids=r.json()['esearchresult']['idlist'];print(ids)
   if not ids:continue
   r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params=dict(db='protein',id=','.join(ids),rettype='fasta',retmode='text'),timeout=25)
   r.raise_for_status()
  assert r.content.startswith(b'>')
  (v/(k+'.fa')).write_bytes(r.content)
  print([w.split()[0] for w in r.text.split('>')[1:]])
  (v/(k+'.info')).write_text(r.url+'\n'+str(r.headers.get('x-uniprot-release',''))+'\n'+hashlib.sha256(r.content).hexdigest())
 except Exception as e:print(str(e)[:150])

