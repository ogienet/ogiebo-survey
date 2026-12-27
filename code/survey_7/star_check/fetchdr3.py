import sys,time,os,pandas as pd; sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from cosmic import net
c=pd.read_csv('/home/claude/night/repo/candidates.csv'); O='/home/claude/lam/dr3plx.csv'; R=[]; t0=time.time()
for r in c.itertuples():
    for a in range(3):
        try: x=net.vizier('I/355/gaiadr3',r.ra_deg,r.dec_deg,3,cols=['Source','RA_ICRS','DE_ICRS','Plx','e_Plx','Gmag','BP-RP','RUWE','pmRA','pmDE']); break
        except Exception as e: x=None; time.sleep(3)
    if not x: print(r.name,'none',flush=True); continue
    y=list(x.values())[0]; y=y.assign(dG=(pd.to_numeric(y.Gmag,errors='coerce')-r.gaia_g).abs()).sort_values('dG').iloc[0]; R.append(dict(name=r.name,tic=r.tic,dr3=y.Source,plx3=y.Plx,eplx3=y.e_Plx,G3=y.Gmag,ruwe3=y.RUWE,sep=y._r,n=len(list(x.values())[0])))
pd.DataFrame(R).to_csv(O,index=False); print('done',len(R),'%.0f s'%(time.time()-t0))
