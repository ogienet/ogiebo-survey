"""sky searched so far on a grid of 1 degree in RA and Dec (rows of equal RA steps), for the map in Figure 2: bit 1 fields searched before, bit 2 sector 44 cameras 2 and 3; tess-point (Burke et al. 2020)"""
import sys,numpy as np,warnings; warnings.filterwarnings('ignore')
from tess_stars2px import tess_stars2px_function_entry as t2p
S=[int(x) for x in sys.argv[1].split(',')]; D=np.arange(-34.5,90,1.0); A=np.arange(0.5,360,1.0); DD,AA=np.meshgrid(D,A,indexing='ij'); keep=(np.cos(np.radians(DD))*0+1)>0; G=np.c_[AA.ravel(),DD.ravel()]; c=np.zeros(len(G),int)
# near the pole one column in several is enough: compute on thinned columns and copy
step=np.maximum(1,np.floor(1/np.cos(np.radians(np.minimum(DD,89.4))))).astype(int); col=np.arange(360)[None,:]; rep=(col//step)*step; use=(rep==col).ravel(); I=np.flatnonzero(use)
for s in S:
    o=t2p(np.arange(len(I)),G[I,0],G[I,1],trySector=s); i=np.asarray(o[0]).astype(int); q=np.asarray(o[4]); ok=(np.asarray(o[3])>0)&(((q==2)|(q==3)) if s==44 else True); c[I[i[ok]]]|=(2 if s==44 else 1); print(s,ok.sum(),flush=True)
C=c.reshape(DD.shape); C=np.take_along_axis(C,rep*np.ones(DD.shape,int),axis=1); np.savez(f'/home/claude/p7/cover1_{S[0]}.npz',D=D,A=A,C=C); print('done',len(I))
