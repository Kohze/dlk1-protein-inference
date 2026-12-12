from pathlib import Path
import pandas as pd,json
from itertools import product
a=Path(__file__).resolve().parent
root=a.parents[1]/'output/manuscripts/DLK1'
def readfa(f):return ''.join(f.read_text().splitlines()[1:]).upper()
cds=readfa(root/'Dlk1_donor_acceptor_print/source_data/dlk1_mouse_A_cds.fa')
genome=readfa(root/'Dlk1_print/source_data/fetal_clone_reference.fa')
aa=dict(zip(map("".join,product("TCAG",repeat=3)),"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
def translate(s):
    prot=''.join(aa[s[i:i+3]] for i in range(0,len(s),3))
    assert prot.endswith('*') and prot.count('*')==1
    return prot[:-1]
ref=json.loads((a/'mouse.json').read_bytes())['sequence']['value']
base=translate(cds)
assert len(base)==len(ref)==385
print('Differences to UniProt',[(i,x,y)for i,(x,y) in enumerate(zip(base,ref),1)if x!=y])
s=ref[349:370]
assert base[349:370]==s
peptides=pd.read_table(a/'peptides.tsv').sequence.to_list()
data=[]
for donor,d0,i in [('C',109459892,690),('D',109459832,630)]:
 for end in [42,45,111,117]+([195] if donor=='C' else []):
    count=109460000+end-d0
    assert cds[i-12:i+count+12]==genome[d0-109452800-12:d0-109452800+count+12]
    prot=translate(cds[:i]+cds[i+count:])
    pos=357-count//3
    assert prot[pos-1]=='S' and prot.count(s)==1
    data.append([donor,end,count,len(prot),pos,ref[305:329] in prot,sum(k in prot for k in peptides)])
out=pd.DataFrame(data,columns=['donor','end_suffix','excised_nt','aa_length','S357_equivalent','reference_TM_retained','shared_peptides'])
out.to_csv(a/'mouse_topology.tsv',sep='\t',index=False)
print(out.to_string(index=False))
import gzip,collections,re
j=(344-1)*3
left=cds[j-10:j];right=cds[j+6:j+16]
pat=re.compile(left+'([ACGT]{6})'+right)
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
assert (left+cds[j:j+6]+right) in genome
summary=[]
def observe(name,records):
    counts=collections.Counter()
    for seq in records:
        if left not in seq and rc(left) not in seq:continue
        for match in pat.findall(seq)+pat.findall(rc(seq)):
            counts[(match,aa[match[:3]]+aa[match[3:]])]+=1
    summary.extend([name,word,prot,count] for (word,prot),count in counts.items())
files=root/'Dlk1_distal_RNA/source_data/reads'
for f in sorted(files.glob('SRR*tsv.gz')):
    with gzip.open(f,'rt') as h:observe(f.name.split('.')[0],(x.split('\t')[2] for x in h))
v=pd.read_table(root/'Dlk1_print/source_data/fetal_liver_cls_reads.tsv.gz')
for name,sub in v[v.capture=='pre'].groupby('platform'):observe('pre_'+name,sub.sequence.dropna())
data=pd.DataFrame(summary,columns=['source','six_bases','aa344_345','matches'])
data.to_csv(a/'residue_checks.tsv',sep='\t',index=False)
print('tested',len(list(files.glob('SRR*tsv.gz'))))
print(data.groupby([data.source.str[:6],'aa344_345']).matches.sum().to_string()[:540])
