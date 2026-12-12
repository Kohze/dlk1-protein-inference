from pathlib import Path
import pandas as pd, numpy as np,sys,re,itertools
from sympy import Matrix
root=Path(__file__).resolve().parent
src=root/'source_data'
def readfa(p):
 return {w.splitlines()[0].split()[0]:''.join(w.splitlines()[1:]).upper() for w in re.split(r'(?m)^>',p.read_text())[1:]}
def norm(w): return w.replace('I','L')
def digest(seq,rule,missed=2):
 c=[0]+[m.end() for m in re.finditer({'trypsin':'[RK](?!P)','trypsin/P':'[RK]','LysC':'K'}[rule],seq) if m.end()<len(seq)]+[len(seq)]
 for m in range(missed+1):
  for i,j in zip(c,c[m+1:]):yield norm(seq[i:j])
seqs=readfa(src/'products.fa')
ref=readfa(src/'refseq.fa');uni=readfa(src/'uniprot.fa')
assert len(seqs)==10 and len(ref)==7 and len(uni)==24
routes=list(seqs);report=[];details=[];sole=[]
for rule in ['trypsin','trypsin/P','LysC']:
 sets={k:set(digest(s,rule)) for k,s in seqs.items()}
 keys=sorted(set.union(*sets.values()))
 model=pd.DataFrame([[int(p in sets[k]) for k in routes] for p in keys],columns=routes,index=keys)
 dbfile=src/('filter_'+rule.replace('/','_')+'.tsv')
 if len(sys.argv)>1:
  db=readfa(Path(sys.argv[1]));assert len(db)==55315
  blob='|'.join(norm(x) for x in db.values())
  found={p for p in keys if p in blob}
  allowed=set()
  for w in db.values():
   if any(p in norm(w) for p in found if len(p)>=6):allowed.update(set(digest(w,rule))&found)
  pd.DataFrame([[p,int(p in found),int(p in allowed)]for p in keys if len(p)>=6],columns=['key','present','enzymatic']).to_csv(dbfile,index=False,sep='\t')
 matches=pd.read_table(dbfile,keep_default_na=False).set_index('key')
 asserts=set(matches.index[matches.present==1])
 choices={'models':set(keys),'deposited':asserts,'enzyme':set(matches.index[matches.enzymatic==1])}
 for k,lib in [('UniProt',uni),('RefSeq',ref)]:
  choices[k]={p for p in keys if any(p in norm(w) for w in lib.values())}
  choices['plus'+k]=asserts|choices[k]
  choices['enzymePlus'+k]=choices['enzyme']|set().union(*(set(digest(x,rule)) for x in lib.values()))
 choices['plusBoth']=choices['plusUniProt']|choices['plusRefSeq']
 for name,hits in choices.items():
  for low,high in [(7,30),(7,40),(7,999),(6,999)]:
   u=model.loc[[p for p in keys if p in hits and low<=len(p)<=high]]
   rank=Matrix(u.values.tolist()).rank()
   eq=[k+'='+l for k,l in itertools.combinations(routes,2) if (u[k]==u[l]).all()]
   report.append([rule,name,low,high,len(u),rank,','.join(eq)])
   if low==7 and high==999 and name in ('models','deposited','plusUniProt','plusRefSeq','plusBoth'):
    for k,l in itertools.combinations(routes,2):details.append([rule,name,k,l,int((u[k]!=u[l]).sum())])
 if rule=='trypsin':
  for t in pd.read_table(src/'database.tsv').query("rule=='trypsin'").itertuples():
   p=norm(t.sequence)
   sole.append([t.route,len(p),int(p in asserts),int(p in choices['enzyme']),*[','.join(i.split('|')[1] if '|' in i else i for i,w in lib.items() if p in norm(w)) for lib in [uni,ref]]])
def write(rows,cols,name):
 t=pd.DataFrame(rows,columns=cols.split());t.to_csv(src/(name+'.tsv'),sep='\t',index=False);return t
write(details,'rule library left right differences','distances')
print(write(sole,'product length deposited enzyme UniProt RefSeq','crossreference').to_string(index=False))
z=write(report,'rule library min_length max_length rows rank identical','comparisons')
print(z.query("min_length==7 and max_length==999 and rule!='LysC'").to_string(index=False))

