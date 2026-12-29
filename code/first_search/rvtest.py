import sys; from rvk2 import *
d=np.load('work/rvk_393946979.npz'); V,L,p=d['V'],d['L'],d['p']; tm=[6512940226435062656,1107146846976017152,5060105897197110144,6501580720836818944,5357273275677035648]
def summ(V,L,p):
    G,K,Z=post(V,L,p,Kmax=80,dK=2); pk=np.exp(Z-Z.max()).sum(0); pk/=pk.sum(); c=np.cumsum(pk); a,b=np.unravel_index(Z.argmax(),Z.shape); return np.interp(.5,c,K+(K[1]-K[0])/2),np.interp(.16,c,K+(K[1]-K[0])/2),np.interp(.84,c,K+(K[1]-K[0])/2),G[a],Z.max()-Z[:,np.abs(K).argmin()].max()
def shift(L,p,k): # inject: move each epoch's likelihood curve by the velocity it would have had
    return np.array([np.interp(V+k*np.sin(2*np.pi*q),V,l) for q,l in zip(p,L)])
for k in (10,16.3,21,40): print('inject K=%.1f -> recovered %.1f (68%%: %.1f to %.1f), lnL gain over no motion %.1f'%((k,)+tuple(summ(V,shift(L,p,k),p)[i] for i in (0,1,2,4))))
rng=np.random.default_rng(3); r=[summ(V,L,rng.uniform(-.5,.5,len(p)))[0] for _ in range(25)]; print('scrambled phases: K scatter %.1f km/s'%np.std(r))
