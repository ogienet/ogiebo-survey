# 2MASS magnitudes and Gaia DR4 colors for all 120 candidates
import sys; sys.path.insert(0,'/home/claude/gbulk'); sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from catg import *
from cosmic import net
import pandas as pd, numpy as np, concurrent.futures as cf, time, warnings; warnings.filterwarnings('ignore')
c=pd.read_csv('/home/claude/night/repo/candidates.csv',dtype={'gaia_dr4_source_id':'int64'}); t0=time.time()
col=['source_id','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','teff','logg','mh','ag','ebpminrp','extinction_origin','ap_origin','parallax','parallax_error','pmra','pmdec']
def one(r):
    for k in range(3):
        try: g=rows('src',int(r.gaia_dr4_source_id),col); return dict(name=r.name,tic=r.tic,**g.iloc[0].to_dict()) if len(g) else None
        except Exception as e: time.sleep(2)
def two(r):
    for k in range(3):
        try:
            x=net.vizier('II/246/out',float(r.ra_deg),float(r.dec_deg),3,cols=['2MASS','Jmag','e_Jmag','Hmag','e_Hmag','Kmag','e_Kmag','Qflg'],tries=2,timeout=60)
            if not x: return dict(name=r.name,tic=r.tic)
            t=list(x.values())[0]; q=t.iloc[0].to_dict(); q['n2m']=len(t); return dict(name=r.name,tic=r.tic,**q)
        except Exception as e: time.sleep(3)
    return dict(name=r.name,tic=r.tic,err=1)
R=[q for q in c.itertuples(index=False)]
with cf.ThreadPoolExecutor(4) as ex: A=[x for x in ex.map(one,R) if x]
pd.DataFrame(A).to_csv('/home/claude/lam/dr4col.csv',index=False); print('dr4',len(A),'%.0f s'%(time.time()-t0),flush=True)
with cf.ThreadPoolExecutor(2) as ex: B=list(ex.map(two,R))
pd.DataFrame(B).to_csv('/home/claude/lam/tm120.csv',index=False); print('2mass',len(B),'%.0f s'%(time.time()-t0))
