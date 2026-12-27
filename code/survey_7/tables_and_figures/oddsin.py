# input of the final odds: combined mass with the Gaia spectra raised by 0.59 of their error. usage: oddsin.py table.csv
import sys,pandas as pd,numpy as np
T=pd.read_csv(sys.argv[1]).set_index('tic'); N={int(l.split()[0]):l.split()[3:5] for f in ('/home/claude/lam/near.txt','/home/claude/nb2/near2.txt','/home/claude/nb3/near3.txt') for l in open(f) if l.strip()}; O=[]
for i,(t,r) in enumerate(T.iterrows()):
    q=[(r.Mt,r.eMt),(r.Mv+0.59*r.eMv,r.eMv)]; q=[x for x in q if np.isfinite(x[0]) and np.isfinite(x[1])]; w=np.array([1/e**2 for _,e in q]); M=(w*np.array([m for m,_ in q])).sum()/w.sum(); e=1/np.sqrt(w.sum()); O.append(f"{i+1}:{t}:{M:.1f}:{e:.1f}:{':'.join(N.get(t,['0','0']))}")
print(' '.join(O))
