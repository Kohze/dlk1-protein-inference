from pathlib import Path
import requests,json
a=Path(__file__).resolve().parent
def get(name,url):
    f=a/name
    if not f.exists():
        r=requests.get(url,timeout=(15,100))
        r.raise_for_status()
        f.write_bytes(r.content)
    return f
for nm,acc in [('mouse','Q09163'),('human','P80370')]:
    get(nm+'.json','https://rest.uniprot.org/uniprotkb/'+acc+'.json')
    get('kinome_'+acc+'.json','https://alphafold.ebi.ac.uk/api/kinase-annotations/'+acc)
get('mmc3.xlsx','https://pmc-oa-opendata.s3.amazonaws.com/PMC11152682.1/mmc3.xlsx')
for p in ['PXD045772','PXD045778']:
    manifest=json.loads(get(p+'.json','https://www.ebi.ac.uk/pride/ws/archive/v2/projects/'+p+'/files?pageSize=100').read_bytes())
    for r in manifest:
        if r['fileName'].endswith('mzid.gz') or (p=='PXD045778' and r['fileName'].endswith('fasta')):
            url=next(t['value'] for t in r['publicFileLocations'] if t['value'].startswith('ftp:')).replace('ftp://','https://')
            f=get(p+('.fasta' if r['fileName'].endswith('fasta') else '.mzid.gz'),url)
            assert f.stat().st_size==r['fileSizeBytes']
urls={'ena.tsv':'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP041249&result=read_run&fields=run_accession,experiment_accession,sample_title,experiment_title,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5,submitted_ftp&format=tsv'}
urls.update({str(j)+'.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM'+str(j)+'&targ=self&form=text&view=full' for j in range(1370475,1370479)})
for name,url in urls.items():get(name,url)

