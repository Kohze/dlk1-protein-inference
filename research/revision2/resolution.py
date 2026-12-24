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

src=root.parent/'source_data/peptides/source_data'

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

# Pairwise separation, based on every modelled digest row

start(440)

panel('a',1,10,'Filtering retains 54 shared peptides and removes all 18 distinguishing peptides')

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

for x,head in [(57,'Before filtering'),(265,'After filtering')]:
 label(x+86,29,head,bold=True,ha='center',size=8.6)
 for j,cap in enumerate(['Shared','Unique','Total']):
  label(x+27+57*j,44,cap,grey,ha='center')
label(5,44,'Model',grey)
for i,n in enumerate(names):
 y=60+17*i
 label(5,y,n,bold=True)
 for x,M in [(57,mi),(265,recovered)]:
  common=int(M[names].min(axis=1).sum())
  total=int(M[n].sum())
  for j,val in enumerate([common,total-common,total]):
   marked=(j==1 and x==265)
   block(x+j*57,y-7,54,14,rust if marked else ['#edf2f7','#fce6d6','#e4eef6'][j])
   label(x+27+j*57,y,str(val),'white' if marked else ink,ha='center',bold=(j==1),size=9)
 label(245,y,r'$\rightarrow$',grey,ha='center',size=11)
label(6,115,'After filtering, all three products have the same peptide profile.',rust,bold=True,size=8.5)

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
