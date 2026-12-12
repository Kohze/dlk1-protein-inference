"""Main figures. All dimensions below are in print points at 158 mm width."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib import ticker
import pandas as pd
import numpy as np
from itertools import combinations
root=Path(__file__).resolve().parent
src=root/'source_data'
out=root/'figures'
out.mkdir(exist_ok=True)
data=out/'values'
data.mkdir(exist_ok=True)
def rd(n):return pd.read_table(src/(n+'.tsv'))
def write(a,n):
    a.to_csv(data/(n+'.tsv'),sep='\t',float_format='%.12g',index=False,lineterminator='\n')
ink='#142c40';grey='#526677';line='#a2b3c0';grid='#d9e3e9'
teal='#00786d';blue='#285a9f';rust='#b84b1e';plum='#764c91';sea='#e5f4f1'
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':8,
    'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':grey,
    'axes.linewidth':.55,'xtick.major.size':2.5,'ytick.major.size':2.5,
    'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.pad':3,'ytick.major.pad':3,
    'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'dlk1-final','axes.unicode_minus':True,
    'savefig.facecolor':'white','mathtext.fontset':'dejavusans','lines.solid_capstyle':'round'})
W=158*72/25.4
def start(height):
    global f,H,checked
    H=height
    f=plt.figure(figsize=(W/72,H/72),dpi=144)
    checked=[]
def label(x,y,t,col=ink,size=8,ha='left',bold=False,**kw):
    return f.text(x/W,1-y/H,t,va='center',ha=ha,fontsize=size,color=col,weight='bold' if bold else 'normal',**kw)
def panel(letter,x,y,t):
    label(x,y-.8,letter,size=11.4,bold=True)
    label(x+14,y,t,size=9.4,bold=True)
def key(x,y,text,col,m='o',ls='-',fill=True):
    f.add_artist(Line2D([x/W,(x+6)/W,(x+12)/W],[1-y/H]*3,marker=m,markevery=[1],ms=4.2,
                        lw=1.1,color=col,ls=ls,mfc=col if fill else 'white',mew=.9,transform=f.transFigure))
    label(x+16,y,text,size=7.8,col=col)
def axes(x,y,w,h,gr='y'):
    a=f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
    a.set_axisbelow(True)
    if gr:a.grid(axis=gr,color=grid,lw=.5)
    return a
def canvas(x,y,w,h,x0=0,x1=None):
    a=axes(x,y,w,h,None);a.set(xlim=(x0,w if x1 is None else x1),ylim=(h,0));a.axis('off');return a
def finish(n):
 f.savefig(out/(n+'.pdf'),metadata=dict(Creator='Matplotlib',Author='Robin Gounder and Samuel Schmidt'))
 f.savefig(out/(n+'.png'),dpi=360)
 plt.close(f)
def block(x,y,w,h,c):
 f.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,color=c,lw=0,transform=f.transFigure,zorder=-2))
z=rd('database');t=rd('mouse_topology');q=rd('peptides')
start(448)
panel('a',1,10,'Nine deletions preserve the same tail sequence')
a=axes(65,40,368,157,None);a.set(ylim=(9.6,-.6),xlim=(0,390),yticks=[],xticks=[1,100,200,300,385],xlabel='Position in the mouse precursor (amino acids)')
a.spines['left'].set_visible(False)
for j in range(10):
 r=t.iloc[j-1];k='A' if not j else r.donor+str(r.end_suffix).zfill(3)
 l=230 if k.startswith('C') else 210
 h=l+r.excised_nt//3
 a.plot([1,385],[j,j],lw=4.4,c='#c6d5df',solid_capstyle='butt')
 if j:
  a.plot([l+.5,h+.5],[j,j],lw=5,c='white',solid_capstyle='butt')
  a.plot([l+.5,h+.5],[j,j],lw=.7,c=grey,ls=':')
 for u in q.itertuples():a.plot([u.start-.5,u.end+.5],[j,j],lw=4.4,c=blue,solid_capstyle='butt')
 if not j or r.reference_TM_retained:a.plot([305.5,329.5],[j,j],c=teal,lw=5,solid_capstyle='butt')
 a.plot(357,j,'D',ms=4,color=rust)
 a.text(-.06,j,k,transform=a.get_yaxis_transform(),ha='right',va='center',color=ink)
label(66,28,'Observed sequences',blue,bold=True);label(220,28,'Membrane segment',teal,bold=True);label(372,28,'Ser357',rust,bold=True)
panel('b',1,247,'Length of each junction peptide')
panel('c',305,247,'Search database')
for x,k in zip([20,104,181,255,339,411],['Route','Trypsin','Trypsin/P','Lys-C','Hit','Accession']):label(x,267,k,grey,ha='center')
for j,(k,g) in enumerate(z.groupby('route')):
 y=286+16*j;r=g.iloc[0];label(20,y,k,ha='center')
 for x,rule in zip([104,181,255],['trypsin','trypsin/P','LysC']):
  n=g.set_index('rule').loc[rule,'length']
  col=teal if n<=30 else ('#d4e4eb' if n<=40 else '#e8eef2')
  block(x-35,y-7.5,70,15,col);label(x,y,str(n),'white' if n<=30 else ink,ha='center',bold=n<=30)
 label(339,y,'Yes' if r.Dlk1 else 'No',ink if r.Dlk1 else rust,ha='center',bold=not r.Dlk1)
 label(411,y,r.ids if r.Dlk1 else '–',ha='center')
label(4,434,'Teal cells fall inside the illustrative 7–30 residue window. A database hit is a sequence match.',grey)
finish('sequence')
start(364)
panel('a',1,9,'Kinases ranked for the tail site')
panel('b',215,9,'DLK1 ranked among substrates')
z=rd('ranks')
for i,ac in enumerate(['Q09163','P80370']):
 h=z[z.protein==ac]
 y=43+i*160
 label(3,y-10,['Mouse  /  Ser357','Human  /  Ser355'][i],ink,bold=True)
 label(438,y-10,['13,077 substrates','12,658 substrates'][i],grey,ha='right')
 for l,w in [(64,92),(218,139)]:
  a=axes(l,y,w,106,'x')
  left=l==64
  a.set(xlim=(0,.51) if left else (0,1020),xticks=[0,.25,.5] if left else [0,500,1000],ylim=(6.55,-.55),yticks=[])
  for j,(_,r) in enumerate(h.iterrows()):
   c=teal if 'MARK' in r.kinase else grey
   if left:
    a.text(-.08,j,r.kinase,va='center',ha='right',transform=a.get_yaxis_transform(),color=c)
    a.barh(j,r.score,color=c,height=.48)
    a.text(1.05,j,f'{r.score:.2f}',va='center',transform=a.get_yaxis_transform())
   else:
    if r.included:
     a.plot([r.best,r.worst],[j,j],lw=3.4,c=c)
     txt=f'{r.best}–{int(r.worst)}'
    else:
     a.plot(995,j,'>',color=rust,ms=4)
     txt='Boundary tie' if r.best<=1000 else '>1,000'
    a.text(1.59,j,txt,va='center',ha='right',transform=a.get_yaxis_transform(),color=c if r.included else rust)
  if i:a.set_xlabel('Site score' if left else 'Rank by best site')
label(2,355,'MARK family',teal,bold=True);label(91,355,'Other candidates',grey,bold=True);label(208,355,'Outside the returned 1,000 substrates',rust,bold=True)
finish('ranks')


# Pairwise separation, based on every modelled digest row
start(440)
panel('a',1,10,'Which peptides separate the three products?')
q=rd('digest').query('length>=7').copy()
q['key']=q.peptide.str.replace('I','L')
mi=pd.crosstab(q.key,q['product']).gt(0).astype(int)
names=['C042','D042','D045']
recovered=rd('incidence').set_index('key')
u=mi[names];diff=u[u.nunique(axis=1)>1]
assert (diff.sum()==6).all() and len(diff)==18
assert not set(diff.index)&set(recovered.index)
assert u.min(axis=1).sum()==54 and (recovered[names].sum()==54).all()
assert q[q.key.isin(diff.index)].spans.all()
label(6,30,'Model',grey)
label(90,30,'Peptides common to all three',grey)
label(298,30,'Junction peptides unique to',grey)
for i,n in enumerate(names):
 label(312+48*i,44,n,rust,ha='center',bold=True)
 label(5,60+16*i,n,bold=True)
 for j in range(54):block(47+4.25*j,55+16*i,3.55,10,teal)
 for j in range(18):block(292+48*(j//6)+6.8*(j%6),55+16*i,5.6,10,rust if j//6==i else '#e4ebef')
label(49,112,'54 shared sequences retained',teal,bold=True)
label(288,112,'18 distinguishing sequences lost',rust,bold=True,size=7.6)
panel('b',1,140,'Number of sequences separating each pair of models')
z=rd('distances')
order=['A','C045','C111','C117','C195','D111','D117']+names
for x,lib,txt in [(1,'models','All predicted peptides'),(226,'deposited','After database filtering')]:
 label(x+120,160,txt,bold=True,ha='center')
 t=z[(z.rule=='trypsin')&(z.library==lib)]
 assert len(t)==45
 m=mi if lib=='models' else recovered
 for i,n in enumerate(order):
  label(x+28,184+i*14,n,rust if n in names else ink,ha='right',size=7.1)
  label(x+41+i*18.6,170,n,rust if n in names else ink,ha='center',size=6.9)
  for j,k in enumerate(order[:i]):
   num=int((m[n]!=m[k]).sum())
   assert t[((t.left==n)&(t.right==k))|((t.right==n)&(t.left==k))].differences.item()==num
   c=rust if not num else mpl.colors.to_hex(plt.cm.Blues(.11+.74*num/40))
   block(x+32+j*18.6,177+i*14,18.1,13.4,c)
   label(x+41+j*18.6,184+i*14,str(num),'white' if not num or num>=23 else ink,ha='center',size=7.3,bold=not num)
label(5,331,'Orange zeros mark identical profiles. Each pair is displayed once.',grey)
panel('c',1,354,'Does another reference restore the missing information?')
z=rd('comparisons')
for x,k,txt in [(0,'models','All models'),(114,'deposited','Deposited FASTA'),(228,'UniProt','UniProt'),(342,'RefSeq','RefSeq')]:
 row=z[(z.rule=='trypsin')&(z.library==k)&(z.min_length==7)&(z.max_length==999)].iloc[0]
 label(x+2,375,txt,bold=True)
 for i in range(10):block(x+2+i*9.8,388,8.4,11,teal if i<row['rank'] else grid)
 label(x+2,412,f"Rank {row['rank']} of 10",bold=True)
 label(x+2,427,f"{row.rows} sequences",grey)
finish('resolution')

