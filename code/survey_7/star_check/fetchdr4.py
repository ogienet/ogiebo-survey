import sys; sys.path.insert(0,'/home/claude/gbulk')
from catg import *
import pandas as pd, concurrent.futures as cf, time
c=pd.read_csv('/home/claude/night/repo/candidates.csv',dtype={'gaia_dr4_source_id':'int64'}); t0=time.time(); col=['source_id','parallax','parallax_error','ruwe','ipd_frac_multi_peak','pmra','pmdec','phot_g_mean_mag']
def one(r):
    for k in range(3):
        try: g=rows('src',int(r.gaia_dr4_source_id),col); return dict(name=r.name,tic=r.tic,**g.iloc[0].to_dict()) if len(g) else None
        except Exception as e: err=repr(e)[:80]; time.sleep(2)
    return None
with cf.ThreadPoolExecutor(4) as ex: R=[x for x in ex.map(one,[q for q in c.itertuples(index=False)]) if x]
pd.DataFrame(R).to_csv('/home/claude/lam/dr4plx.csv',index=False); print(len(R),'%.0f s'%(time.time()-t0))
