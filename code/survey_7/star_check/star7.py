"""star check of the new candidates: 2MASS K and Gaia DR4 colors -> radius by Kervella et al. 2004, beside our radius; the relation is tested on the 120 old stars first"""
import sys; sys.path.insert(0,'/home/claude/gbulk'); sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from catg import *; from cosmic import net
import pandas as pd,numpy as np,time,warnings,os; warnings.filterwarnings('ignore')
P7='/home/claude/p7/'; T=pd.read_csv(P7+'table.csv',dtype={'dr4':'int64'}); old=pd.read_csv('/home/claude/lam/star120.csv')
def V_of(G,c): return G-(-0.02704+0.01424*c-0.2156*c**2+0.01426*c**3)            # Riello et al. 2021
def radius(G,bp,rp,K,ag,ebr,plx):
    c=bp-rp; V=V_of(G,c); Ebv=ebr/1.25 if np.isfinite(ebr) else ag/2.45; V0=V-3.1*Ebv; K0=float(K)+0.044-0.306*Ebv; th=10**(0.0755*(V0-K0)+0.5170-0.2*K0); return th*1e-3/206265*(1000/(plx+0.03))*3.0857e16/2/6.957e8   # log theta_LD = 0.0755 (V-K) + 0.5170 - 0.2 K
o=old[old.Kmag.notna()]; R=np.array([radius(r.phot_g_mean_mag,r.phot_bp_mean_mag,r.phot_rp_mean_mag,r.Kmag,r.ag,r.ebpminrp,r.parallax) for r in o.itertuples()]); q=R/o.R2m; print('same as before?',round(float(q.median()),4),round(float(q.std()),4)); fac=float(q.median()) if abs(q.median()-1)<.02 else 1.
col=['source_id','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','teff','logg','ag','ebpminrp','parallax','parallax_error']; O=[]
have=pd.read_csv(P7+'new2m.csv') if os.path.exists(P7+'new2m.csv') else pd.DataFrame(columns=['tic'])
for r in T.itertuples():
    if r.tic in set(have.tic): continue
    g=None; k=None
    for a in range(3):
        try: g=rows('src',int(r.dr4),col).iloc[0]; break
        except Exception as e: time.sleep(2)
    for a in range(3):
        try: x=net.vizier('II/246/out',float(r.ra),float(r.dec),3,cols=['2MASS','Jmag','Hmag','Kmag','e_Kmag','Qflg'],tries=2,timeout=60); k=list(x.values())[0].iloc[0] if x else None; break
        except Exception as e: time.sleep(3)
    if g is None or k is None: print(r.tic,'no data',g is None,k is None); continue
    R2=radius(g.phot_g_mean_mag,g.phot_bp_mean_mag,g.phot_rp_mean_mag,float(k.Kmag),g.ag,g.ebpminrp,g.parallax)/fac; O.append(dict(tic=r.tic,Kmag=k.Kmag,e_Kmag=k.e_Kmag,Qflg=k.Qflg,R2m=R2,Rs=r.Rs,ratio=R2/r.Rs,ag=g.ag)); print(O[-1],flush=True)
d=pd.concat([have,pd.DataFrame(O)],ignore_index=True); d.to_csv(P7+'new2m.csv',index=False); print(len(d))
