"""Interpret public AlphaFold Kinome predictions against DLK1 topology, not as measured enzyme activity."""
from pathlib import Path
import pandas as pd,numpy as np,json,gzip,re,hashlib,openpyxl
from collections import Counter
a=Path(__file__).resolve().parent
src=a.parents[1]/'output/manuscripts/DLK1/Dlk1_print/source_data'
data=[]
for species,accession in [('human','P80370'),('mouse','Q09163')]:
    u=json.loads((a/(species+'.json')).read_bytes())
    assert u['primaryAccession']==accession
    seq=u['sequence']['value']
    spans=[(f['location']['start']['value'],f['location']['end']['value'],f['description']) for f in u['features'] if f['type'] in ['Transmembrane','Topological domain']]
    af=json.loads((a/('kinome_'+accession+'.json')).read_bytes())['results']
    proj=pd.read_table(src/f'fetal_dlk1_{species}_coding_projection.tsv')
    if species=='mouse':mouse=seq
    for s in af:
        pos=s['unp_residue_number']
        assert s['substrate_accession']==accession and seq[pos-1]==s['unp_residue_name']
        compartment=next(c for l,r,c in spans if l<=pos<=r)
        row=dict(species=species,accession=accession,site=seq[pos-1]+str(pos),context=seq[pos-8:pos+7],canonical_topology=compartment,trust=s['confidence_classification'],ETD10=s['site_prediction_confidence'])
        for j,k in enumerate(s['kinases'][:10],1):
            row['candidate_'+str(j)]=k['kinase_name']
            row['score_'+str(j)]=k['score']
        for z in proj.itertuples():
            l,r=z.first_affected_reference_codon,z.last_affected_reference_codon
            assert z.codon_phase==0 and z.canonical_segment==seq[l-1:r]
            row['del'+str(z.excised_bases)]='lost' if l<=pos<=r else str(pos if pos<l else pos-(r-l+1))
        data.append(row)
pd.DataFrame(data).to_csv(a/'kinome_sites.tsv',sep='\t',index=False)
book=openpyxl.load_workbook(a/'mmc3.xlsx',read_only=True,data_only=True)
records=[]
for tab in ['Table S1','Table S2','Table S5','Table S6']:
    rows=list(book[tab].values)
    for r in rows[3:]:
        if re.search(r'^(DLK1|MARK[1-4]|MAPK14|CSNK2A1|CAMK2A|PRKD1)(_|$)',str(r[1]),re.I) or re.search(r'Q09163|P80370',str(r[0])):
            records.append([tab,*r[:3],*r[3:12],r[12],r[13],r[-2],r[-1]])
    print(tab,len(rows)-3)
pd.DataFrame(records,columns=['table','accession','gene','description',*[f'log2_{j}' for j in range(1,10)],'early_log2FC','early_FDR','complete_log2FC','complete_FDR']).to_csv(a/'adipocyte_proteins.tsv',sep='\t',index=False)
fa={s.split('|')[1]:''.join(s.splitlines()[1:]) for s in (a/'PXD045778.fasta').read_text(encoding="utf-8").split('>') if ' GN=Dlk1 ' in s}
assert fa['Q09163']==mouse and len(fa)==9
targets={}
for z in pd.read_table(src/'fetal_dlk1_mouse_coding_projection.tsv').itertuples():
    targets[z.excised_bases]=mouse[:z.first_affected_reference_codon-1]+mouse[z.last_affected_reference_codon:]
def evidence(pxd):
    xml=gzip.open(a/(pxd+'.mzid.gz'),'rb').read()
    names=[k for k in fa if ('accession="'+k+'"').encode() in xml]
    print(pxd,names)
    if not names:
        assert b'NLLLQYNSGEE' not in xml and b'IDMTTFNK' not in xml
        return []
    assert names==['Q09163']
    entry=re.search(b'<DBSequence accession="Q09163"[^>]+ id="([^"]+)"',xml)[1]
    matches=re.findall(b'<PeptideEvidence [^>]+dBSequence_ref="'+entry+b'"[^>]+>',xml)
    ids={re.search(b' id="([^"]+)"',m)[1]:tuple(map(int,re.search(b'end="(.*?)" start="(.*?)"',m).groups()[::-1])) for m in matches}
    hits=Counter()
    for ref in re.finditer(b'<PeptideEvidenceRef peptideEvidence_ref="([^"]+)"',xml):
        if ref[1] not in ids:continue
        pos=xml.rfind(b'<SpectrumIdentificationItem ',max(0,ref.start()-2500),ref.start())
        assert pos>=0 and b'passThreshold="true"' in xml[pos:ref.start()]
        hits[ids[ref[1]]]+=1
    return [[pxd,l,r,mouse[l-1:r],n,*[mouse[l-1:r] in targets[k] for k in [219,225,303]]] for (l,r),n in sorted(hits.items())]
ev=evidence('PXD045772')+evidence('PXD045778')
print(ev)
pd.DataFrame(ev,columns=['project','start','end','sequence','passing_evidence_refs','also_219','also_225','also_303']).to_csv(a/'peptides.tsv',sep='\t',index=False)

