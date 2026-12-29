import sys; from rvk2 import *; import pandas as pd
tic,sid,P,T0,teff,logg=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),float(sys.argv[6])
T=template(teff,logg); ss=[]
for s in T.source_id.values:
    if not os.path.exists(f'work/tmpl_{s}.npz'):
        x=getspec(s)
        if x is None: continue
        np.savez(f'work/tmpl_{s}.npz',w=x[0],f=x[1])
    ss.append(s)
    if len(ss)>=4: break
for lab,PP,TT in (('P',P,T0),('2P',2*P,T0),('2P alt',2*P,T0+P)):
    V,L,p=run(tic,f'work/rvs_{tic}.zip',sid,PP,TT,ss)
    s=L.sum(0); j=s.argmax()
    if lab=='P': q=V[(s[j]-s)<0.5]; print('stack v',V[j],'1sig',q.min(),q.max(),'dlnL',round(s[j]-np.median(s),1),'n',len(p))
    G,K,Z=post(V,L,p,Kmax=200,dK=2.5); a,b=np.unravel_index(Z.argmax(),Z.shape); pk=np.exp(Z-Z.max()).sum(0); pk/=pk.sum(); c=np.cumsum(pk); print(lab,'best g,K',G[a],K[b],'gain over K=0 %.1f'%(Z.max()-Z[:,np.abs(K).argmin()].max()),'K med %.1f 68%% [%.1f,%.1f] 99.7%% [%.1f,%.1f]'%tuple(np.interp(x,c,K+(K[1]-K[0])/2) for x in(.5,.16,.84,.0015,.9985)))
