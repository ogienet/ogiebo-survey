# repeat, star by star: (a) main catalogue origin flag, (b) every source-environment entry within 5 arcsec of the star, whatever its parent
import sys, os; sys.dont_write_bytecode=True; sys.path.insert(0,'/home/claude/skeptic2/code'); sys.path.insert(0,'/home/claude/skeptic3/code16')
from gaia_nb import tap
import pandas as pd, numpy as np, time
from final import ORD16,ORD7
i=dict(gaia_dr4='int64',tic='int64'); T=pd.concat([pd.read_csv(f'/home/claude/{d}/targets_ref.csv',dtype=i) for d in ('skeptic','skeptic2')]).drop_duplicates('tic',keep='last').set_index('tic')
ALL=[5672515,73487492,201041230,129864050,76039948,186384634,388135363,236960962,440825607]+ORD16+ORD7+[308025598,116246863,115967979,29289821,274928255,85461306,157365014]
F='/home/claude/skeptic3/data_f/env39_cone.csv'; have=pd.read_csv(F) if os.path.exists(F) else pd.DataFrame(columns=['tic']); done=set(have.tic); t0=time.time()
for t in ALL:
    if t in done: continue
    if time.time()-t0>95: print('time up; rerun'); break
    r=T.loc[t]; a=tap(f"select source_id,astrometry_origin,ruwe,phot_g_mean_mag from gaiadr4.gaia_source where source_id={int(r.gaia_dr4)}"); q=tap(f"select source_id,parent_source_id,distance(point({r.ra},{r.dec}),point(ra,dec))*3600 as sep,matched_to_parent,phot_g_mean_mag,parallax,parallax_error,pmra,pmdec,astrometric_n_obs from gaiadr4.gaia_source_environment where 1=contains(point(ra,dec),circle({r.ra},{r.dec},{5/3600.}))")
    if isinstance(a,str) or isinstance(q,str): print(t,'ERR',(a if isinstance(a,str) else q)[:120],flush=True); continue
    rows=q.assign(tic=t,origin=a.astrometry_origin.iloc[0] if len(a) else 'NO ROW') if len(q) else pd.DataFrame([dict(tic=t,origin=a.astrometry_origin.iloc[0] if len(a) else 'NO ROW',sep=np.nan)])
    have=pd.concat([have,rows],ignore_index=True); have.to_csv(F,index=False); print(t,'origin',rows.origin.iloc[0],'| environment entries within 5":',len(q),'' if not len(q) else '; '.join(f"{x.sep:.2f}\" G {x.phot_g_mean_mag:.1f} plx {x.parallax:.2f} pm {x.pmra:.1f},{x.pmdec:.1f}{' (the star itself)' if x.matched_to_parent else ''}" for x in q.sort_values('sep').itertuples()),flush=True)
print(have.tic.nunique(),'of 39 done')
