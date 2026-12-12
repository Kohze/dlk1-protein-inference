from pathlib import Path
import pandas as pd,numpy as np,re,sys,json
b=Path(__file__).resolve().parent
a=b.parent/'dlk1_computational_audit'
d=b.parents[1]/'output/manuscripts/DLK1'
def save(t,name):t.to_csv(b/(name+'.tsv'),sep='\t',index=False)
from openpyxl import load_workbook
out=[]
for f in b.glob('*.xlsx'):
 book=load_workbook(f,read_only=True,data_only=True)
 for sh in book:
  terms=['DLK1','P80370','Q09163','QYNSGE','YAP1','WWTR1','NF2','CDC25C','STK4','MARK2','MARK3']
  c=np.zeros(len(terms),int)
  for n,row in enumerate(sh.values,1):
   s=' '.join(str(t) for t in row if isinstance(t,str)).upper()
   c+=[k in s for k in terms]
  out.append([f.name,sh.title,n,*c])
 book.close()
 save(pd.DataFrame(out,columns=['file','sheet','rows',*terms]),'ms_check')
print(len(out))
