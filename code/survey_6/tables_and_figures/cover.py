"""sky that the survey has searched, on a grid of 2 degrees, from the TESS pointing model tess-point (Burke et al. 2020)"""
import numpy as np,warnings; warnings.filterwarnings('ignore')
from tess_stars2px import tess_stars2px_function_entry as t2p
def grid(st=2.0):
    return np.array([(a,d) for d in np.arange(-40,90,st) for a in np.arange(max(1,int(round(360*np.cos(np.radians(d))/st))))*360./max(1,int(round(360*np.cos(np.radians(d))/st)))])
if __name__=='__main__':
    G=grid(); c=np.zeros(len(G),int)
    for s in list(range(14,27))+[42,44,46]:
        o=t2p(np.arange(len(G)),G[:,0],G[:,1],trySector=s); i=np.asarray(o[0]).astype(int); q=np.asarray(o[4]); ok=(np.asarray(o[3])>0)&(((q==2)|(q==3)) if s==44 else True); c[i[ok]]|=(2 if s==44 else 1); print(s,ok.sum(),flush=True)
    np.savez('/home/claude/p6/cover.npz',G=G,c=c); print(len(G),(c&1).astype(bool).sum(),((c==2)).sum())
