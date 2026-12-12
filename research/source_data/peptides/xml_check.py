from pathlib import Path
import gzip,sys,re
import pandas as pd
from collections import Counter
import xml.parsers.expat
root=Path(__file__).resolve().parent
src=root/'source_data'
cache=Path(sys.argv[1])
db={rec.split('|')[1] for rec in re.split(r'(?m)^>',(cache/'PXD045778.fasta').read_text())[1:] if ' GN=Dlk1 ' in rec}
assert len(db)==9
rec=pd.read_table(src/'peptides.tsv')
target=set(rec.sequence)
cov=pd.read_table(src/'filter_trypsin.tsv',keep_default_na=False)
keys=set(cov.key[cov.present.eq(1)&cov.key.str.len().ge(7)])
rows=[]
for ac in ('PXD045772','PXD045778'):
 ids={};peps={};hits={};cnt=Counter();seen=Counter();stack={}
 def start(tag,param):
  if tag=='DBSequence' and param['accession'] in db:ids[param['id']]=param['accession']
  elif tag=='Peptide':stack['id']=param['id']
  elif tag=='PeptideSequence':stack['seq']=''
  elif tag=='PeptideEvidence' and param['dBSequence_ref'] in ids:hits[param['id']]=param['peptide_ref']
  elif tag=='SpectrumIdentificationItem' and param.get('passThreshold') in ['true','1']:
   stack['item']=param['peptide_ref']
   if stack['item'] in peps:seen[peps[stack['item']]]+=1
  elif tag=='PeptideEvidenceRef' and param['peptideEvidence_ref'] in hits and 'item' in stack:
   assert hits[param['peptideEvidence_ref']]==stack['item']
   cnt[peps[stack['item']]]+=1
 def data(t):
  if 'seq' in stack:stack['seq']+=t
 def end(tag):
  if tag=='PeptideSequence':
   pep=stack.pop('seq')
   if pep.replace('I','L') in keys:peps[stack['id']]=pep
  elif tag=='SpectrumIdentificationItem':stack.pop('item',None)
 parser=xml.parsers.expat.ParserCreate()
 parser.StartElementHandler=start;parser.EndElementHandler=end;parser.CharacterDataHandler=data
 with gzip.open(cache/(ac+'.mzid.gz'),'rb') as f:parser.ParseFile(f)
 print(ac,list(ids.values()),cnt,len(seen),seen.most_common(12))
 expected=rec[rec.project==ac].set_index('sequence').passing_evidence_refs.to_dict()
 assert dict(cnt)==expected
 for k in sorted(target|set(seen)):rows.append([ac,k,cnt[k],seen[k]])
pd.DataFrame(rows,columns=['project','sequence','Dlk1_evidence','all_passing_items']).to_csv(src/'xml_check.tsv',sep='\t',index=False)
