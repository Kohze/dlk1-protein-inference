"""Plot peptide coverage in the two constructed schedules from verify.py."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import csv
root=Path(__file__).resolve().parent
with (root/'schedule.csv').open() as f:
    data=list(csv.DictReader(f))
assert len(data)==6
ink='#172F43'
blue='#215786'
light='#D7E9F5'
grey='#EBEFF2'
rust='#943611'
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'pdf.fonttype':42})
fig=plt.figure(figsize=(6.22,2.85))
ax=fig.add_axes([0,0,1,1])
ax.set_xlim(0,448)
ax.set_ylim(0,205)
ax.axis('off')
def label(x,y,s,size=9,bold=False,align='center',color=ink):
    ax.text(x,y,s,ha=align,va='center',weight='bold' if bold else 'normal',fontsize=size,color=color)
label(162,196,'Additional peptides per sample',10,True)
label(365,196,'What can be resolved?',10,True)
xs=[86,128,170,212,257,327,403]
names=['C042','D042','D045','C195','Total','3 class totals','10 products']
for x,s in zip(xs,names):label(x,179,s,8.8,True)
for y in [187,171,89,6]:ax.plot([0,447],[y,y],color='#A9BBC8',lw=.6)
for v in [234,281]:ax.plot([v,v],[6,187],color='#A9BBC8',lw=.6)
for n,(kind,desc) in enumerate([('segregated','One informative group per sample'),('balanced','All three informative groups per sample')]):
    ytop=161-82*n
    label(3,ytop,desc,9.1,True,'left')
    rows=[r for r in data if r['schedule']==kind]
    for j,row in enumerate(rows):
        y=ytop-16-19*j
        label(3,y,'Sample '+row['run'],8.9,False,'left')
        nums=[int(row[a]) for a in names[:4]]
        assert sum(nums)==8
        for x,v in zip(xs,nums):
            ax.add_patch(Rectangle((x-20,y-8.6),40,17.2,facecolor={0:grey,2:light,6:blue}[v],lw=0))
            label(x,y,str(v),9.5,True,color='white' if v==6 else ink)
        label(xs[4],y,str(sum(nums)),9.5,True)
        for x,yes in zip(xs[5:],[int(row['recoverClasses'])==1,int(row['rank'])==10]):
            label(x,y,'Yes' if yes else 'No',9.5,True,color=blue if yes else rust)
fig.savefig(root/'schedule.pdf',metadata={'CreationDate':None,'ModDate':None})
