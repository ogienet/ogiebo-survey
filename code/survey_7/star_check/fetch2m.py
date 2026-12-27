import sys,time,os,pandas as pd; sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from cosmic import net
c=pd.read_csv('/home/claude/night/repo/candidates.csv'); O='/home/claude/lam/twomass.csv'; R=[]; t0=time.time()
c=c[c.star_radius_rsun<0.95]; print(len(c),'stars below 0.95 solar radii',flush=True)
for r in c.itertuples():
    for a in range(3):
        try: x=net.vizier('II/246/out',r.ra_deg,r.dec_deg,3,cols=['2MASS','Jmag','Hmag','Kmag','e_Kmag','Qflg']); break
        except Exception as e: x=None; time.sleep(3)
    if not x: print(r.name,'none',flush=True); continue
    y=list(x.values())[0].iloc[0]; R.append(dict(name=r.name,tic=r.tic,J=y.Jmag,H=y.Hmag,K=y.Kmag,eK=y.e_Kmag,q=y.Qflg,sep=y._r))
pd.DataFrame(R).to_csv(O,index=False); print('done',len(R),'%.0f s'%(time.time()-t0))
