"""Main figures. All dimensions below are in print points at 158 mm width."""
from init import *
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
src=r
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
 f.savefig(out/(n+'.png'),dpi=180)
 plt.close(f)
def block(x,y,w,h,c):
 f.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,color=c,lw=0,transform=f.transFigure,zorder=-2))

def segment(x,y,x1,y1,color,th=1):
 f.add_artist(Line2D([x/W,x1/W],[1-y/H,1-y1/H],color=color,lw=th,transform=f.transFigure))
def pt(x,y,c,ms=4,m='o'):
 f.add_artist(Line2D([x/W],[1-y/H],marker=m,ms=ms,color=c,mew=0,transform=f.transFigure))
def band(y):segment(2,y,445,y,grid,.7)
start(343)
panel('a',2,11,'Human ACVR2B contacts mapped onto mouse DLK1')
t=rd('contact_map');u=t.pivot(index='mouse',columns='ligand',values='distance')
a1=u[u.max(axis=1)<=4.5].dropna();assert len(a1)==19
def px(p):return 65+(p-185)*6.07
for k,p0 in enumerate([188,195,205,211,219,229,235,246]):
 label(px(p0),36,str(p0),grey,7.3,'center')
for p0 in a1.index:
 co=blue if p0<=205 else rust
 block(px(p0)-2.4,44,4.8,9,co)
for i,(lab,cut)in enumerate([('A',246),('C donor',230),('D donor',210)]):
 y=69+i*19;label(2,y,lab,ink,8,bold=True);block(px(185),y-4,px(246)-px(185)+3,8,grid);block(px(185),y-4,px(cut)-px(185)+3,8,sea)
 for j in a1.index:
  if j<=cut:pt(px(j),y,teal,4.5)
  else:pt(px(j),y,rust,4,'s')
for x1,x2,yy in [(214,225,129),(219,235,140),(237,246,129)]:
 co=rust if x1==219 else grey
 for k in (x1,x2):
  segment(px(k),119,px(k),yy,co,.8);pt(px(k),119,co,3.8)
 segment(px(x1),yy,px(x2),yy,co,.8)
label(2,129,'Reference cysteine pairs in EGF6',grey,7.8)
label(2,151,'Observed peptide 198–205',blue,7.8,bold=True)
label(230,151,'C products split the 219–235 pair',rust,7.8,bold=True)
segment(px(198)-2,57,px(205)+2,57,blue,1.3)
band(164)
panel('b',2,180,'Coverage of the three classes')
panel('c',238,180,'Targeted spectrum check')
for j,t1 in enumerate(['A','C','D']):label(146+j*26,204,t1,grey,8,'center',True)
for i,q in enumerate(rd('class_rank').iloc[[0,1,2,4,3]].itertuples()):
 y=223+19*i;label(4,y,['Adipocyte peptides','Mouse atlas','Reference digest','Add one C042 row','All model peptides'][i],ink,7.8)
 for j,q1 in enumerate([q.A,q.C,q.D]):
  block(136+j*26,y-7,20,14,teal if q1 else grid)
  label(146+j*26,y,'Yes' if q1 else 'No','white' if q1 else grey,7.4,'center',True)
label(4,321,'Identifiable totals under a linear response model',grey,7.6)
ax=axes(281,208,153,85)
q=rd('PXD045772_summary')
for lab,jj,co,m in [('control',q.group=='control',teal,'o'),('junction',q.group.str.match('^[CD]'),rust,'s')]:
 z1=q[jj];ax.scatter(z1.fraction*100,z1.shuffle_tail,s=16,c=co,marker=m,edgecolors='white',linewidths=.35)
ax.set(xlim=(-4,105),ylim=(-.05,1.07),xlabel='Matched cuts (%)',ylabel='Shuffle fraction')
key(252,196,'Shared controls',teal,ls='none');key(350,196,'Junctions',rust,'s','none')
finish('contacts')
