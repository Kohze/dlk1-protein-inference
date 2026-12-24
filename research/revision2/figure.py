import numpy as np,pandas as pd,matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3cdd5','text.color':'#122e47','axes.labelcolor':'#122e47','xtick.color':'#344e64','ytick.color':'#122e47','pdf.fonttype':42})
blue='#0e6586';red='#b9472d'
f,ax=plt.subplots(1,2,figsize=(7,2.35))
for a,M,label in zip(ax,[np.c_[6*np.eye(3,dtype=int),[2]*3],np.full((3,4),2)],['A   No sample reaches rank 10','B   Every sample reaches rank 10']):
 assert np.all(M.sum(0)==6) and np.all(M.sum(1)==8)
 a.imshow(M,vmin=0,vmax=6,cmap='Blues',aspect='auto')
 for i,j in np.ndindex(M.shape):a.text(j,i,str(M[i,j]),ha='center',va='center',color='white' if M[i,j]>3 else '#123657',fontsize=12)
 a.set(xticks=range(4),xticklabels=['C042','D042','D045','C195'],yticks=range(3),yticklabels=['Run 1','Run 2','Run 3'])
 a.set_title(label,fontsize=10,loc='left')
f.tight_layout();f.savefig('schedule.pdf',bbox_inches='tight')

