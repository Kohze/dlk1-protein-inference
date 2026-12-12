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
from collections import Counter
import gzip,itertools,random,bisect
P=1.0072764666;water=18.010564684
aa=dict(zip('ARNDCEQGHILKMFPSTWYV',[71.037114,156.101111,114.042927,115.026943,103.009185+57.021464,129.042593,128.058578,57.021464,137.058912,113.084064,113.084064,128.094963,131.040485,147.068414,97.052764,87.032028,101.047679,186.079313,163.063329,99.068414]))
def masses(w,mode):
 x=np.array([aa[t] for t in w])
 if mode.startswith('TMT'):
  x[0]+=229.162932
  for i,t in enumerate(w):
   if t=='K':x[i]+=229.162932
 if mode.endswith('phos'):x[w.index('S')]+=79.966331
 return x
def gettargets(tag):
 obs=pd.read_table(B/'source_data/peptides.tsv')
 dgs=pd.read_table(B/'source_data/digest.tsv')
 targets={}
 if tag=='PXD045772':
  for w in obs.sequence:targets[w,'plain']='control'
  for r in dgs[dgs.spans & (dgs.length<=40)].itertuples():targets[r.peptide,'plain']=r.product
  for r in pd.read_table(B/'source_data/database.tsv').itertuples():
   if r.rule=='trypsin/P' and r.length<=40:targets[r.sequence,'plain']=r.route+'-P'
  for w in pd.read_table(o/'atlas_matches.tsv').query('compatible=="A"').peptide:targets[w,'plain']='A'
  targets['NLLLQYNSGEELAVNIIFPEK','plain']='tail'
 else:
  targets['NLLLQYNSGEELAVNIIFPEK','TMTphos']='tailS'
  targets['NLLLQYNSGEELAVNIIFPEK','TMT']='tail'
  t=gzip.open(a/'PXD045778.mzid.gz','rb').read().decode()
  control=set()
  for m in re.finditer(r'<Peptide id="([^"]+)">(.*?)</Peptide>',t,flags=re.S):
   w=re.search(r'<PeptideSequence>(.*?)<',m[2])[1]
   if len(w)<10 or len(w)>20 or w.count('S')!=1 or not w.endswith('K') or w.count('K')!=1:continue
   mods=re.findall('monoisotopicMassDelta="([^"]+)" location="([0-9]+)',m[2])
   if not ('79.966331',str(w.index('S')+1)) in mods or [x[0] for x in mods].count('229.162932')!=2:continue
   if 'M' in w or 'C' in w or len(mods)!=3:continue
   control.add(w)
   if len(control)==12:break
  for w in sorted(control):targets[w,'TMTphos']='phoscontrol'
 return targets
def score(m,z,peaks):
 ion=np.cumsum(m)[:-1];ion2=m.sum()-ion+water
 fragments=np.stack([a/c+P for c in range(1,1+min(z-1,2)) for a in [ion,ion2]])
 idx=np.searchsorted(peaks,fragments)
 errs=np.minimum(abs(peaks[np.maximum(0,idx-1)]-fragments),abs(peaks[np.minimum(len(peaks)-1,idx)]-fragments))
 match=errs<=.02
 hits=match.any(axis=0)
 return int(hits.sum()),int(match.sum()),max(map(len,''.join(str(int(x)) for x in hits).split('0')))
def run(tag):
 targets=gettargets(tag);print('targets',tag,len(targets),flush=True)
 options=[]
 for (w,mode),group in targets.items():
  m=masses(w,mode)
  for iso in [0,1]:
   for z in range(2,7):
    mz=(m.sum()+water+iso*1.003354835)/z+P
    options.append((mz,z,w,group,iso,mode))
 options.sort();mzlist=[r[0] for r in options]
 cnt=Counter();rows=[];left=b'';raw={};h=hashlib.sha256()
 for path in sorted((ac/tag).glob('*'),key=lambda f:int(f.name)):
  chunk=path.read_bytes();h.update(chunk)
  ls=(left+chunk).split(b'END IONS');left=ls.pop()
  for data in ls:
   mh=re.search(rb'PEPMASS=([0-9.]+)',data)
   if mh is None:continue
   mz=float(mh[1]);cnt['spectra']+=1
   j=bisect.bisect_left(mzlist,mz*.999989)
   if j>=len(options) or mzlist[j]>mz*1.000011:continue
   charge=re.search(rb'CHARGE=(\d+)\+',data)
   if not charge:continue
   z=int(charge[1])
   for expected,chg,w,group,iso,mode in options[j:bisect.bisect_right(mzlist,mz*1.000011)]:
    ppm=(mz-expected)/expected*1e6
    if abs(ppm)>10 or z!=chg:continue
    ix=re.search(rb'SpectrumID: "(\d+)"',data)[1].decode()
    source=data.split(b'.raw"')[0].split(b'\\')[-1].decode()
    peaks=np.array([float(w)for w in re.findall(rb'(?m)^([0-9.]+) ',data)])
    if not len(peaks):continue
    peaks.sort()
    matched,ions,run=score(masses(w,mode),z,peaks)
    raw[len(rows)]=peaks
    rows.append([group,w,mode,source,ix,iso,z,mz,ppm,len(peaks),matched,len(w)-1,matched/(len(w)-1),ions,run])
 assert not left.strip()
 print(tag,h.hexdigest(),cnt,flush=True)
 df=pd.DataFrame(rows,columns='group peptide mode source spectrum isotope charge mz ppm peaks cuts possible fraction ions longest'.split())
 save(df,tag+'_spectra')
 save(pd.DataFrame([[g,w,m,len(df[(df.peptide==w)&(df['mode']==m)])] for (w,m),g in targets.items()],columns=['group','peptide','mode','candidates']),tag+'_panel')
 rgen=np.random.default_rng(20261212);res=[]
 for (w,mode),j in df.groupby(['peptide','mode']):
  k=j.sort_values(['cuts','ions','longest'],ascending=False).index[0]
  best=df.loc[k];target=masses(w,mode)
  if best.cuts>=3:
   test=[]
   for trial in range(199):
    mm=np.r_[rgen.permutation(target[:-1]),target[-1]]
    test.append(max(score(mm,int(df.loc[i,'charge']),raw[i])[:2]for i in j.index))
   rank=(1+sum(x>=(best.cuts,best.ions)for x in test))/200
  else:rank=1.
  res.append([best['group'],w,mode,len(j),best.spectrum,best.cuts,best.possible,best.fraction,best.longest,rank])
 out=pd.DataFrame(res,columns='group peptide mode candidates spectrum cuts possible fraction longest shuffle_tail'.split())
 save(out,tag+'_summary')
 print(out.sort_values('fraction',ascending=False).round(3).head(12).to_string(index=False),flush=True)
if __name__=='__main__':
 for tag in ['PXD045778','PXD045772']:run(tag)

