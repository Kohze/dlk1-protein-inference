from pathlib import Path
import requests,json
from concurrent.futures import ThreadPoolExecutor
b=Path(__file__).resolve().parent
a=b.parent/'dlk1_computational_audit'
def pull(ac):
 f=b/(ac+'_0.json')
 if f.exists():return
 try:
    x=requests.get('https://alphafold.ebi.ac.uk/api/kinase-substrates/'+ac,params={'limit':1000},timeout=(12,62))
    print(ac,x.status_code,len(x.content),x.text[550:725],flush=True)
    if x.ok:f.write_bytes(x.content)
 except Exception as ex:print(str(ex)[:90])
targets=[]
for ac,n in [('Q09163',357),('P80370',355)]:
 for r in json.loads((a/('kinome_'+ac+'.json')).read_bytes())['results']:
  if r['unp_residue_number']==n:targets.extend(x['kinase_accession'] for x in r['kinases'][:7])
with ThreadPoolExecutor(3) as pool:list(pool.map(pull,targets))
