# is the archive complete around each star? stars in gaia_source within 60 arcsec against the coordinator's saved list, and number of source-environment entries within 0.25 deg
import sys, os; sys.dont_write_bytecode=True; sys.path.insert(0,'/home/claude/skeptic2/code'); sys.path.insert(0,'/home/claude/skeptic3/code16')
from gaia_nb import tap
import pandas as pd, numpy as np
from final import ORD16,ORD7
i=dict(gaia_dr4='int64',tic='int64'); T=pd.concat([pd.read_csv(f'/home/claude/{d}/targets_ref.csv',dtype=i) for d in ('skeptic','skeptic2')]).drop_duplicates('tic',keep='last').set_index('tic'); N=pd.concat([pd.read_csv(f'/home/claude/{d}/gaia/neighbours.csv',dtype=dict(source_id='int64')) for d in ('skeptic','skeptic2')])
ALL=[5672515,73487492,201041230,129864050,76039948,186384634,388135363,236960962,440825607]+ORD16+ORD7+[308025598,116246863,115967979,29289821,274928255,85461306,157365014]; R=[]
for t in ALL:
    r=T.loc[t]; sv=N[(N.tic==t)&(N.sep<60)].source_id.nunique(); a=tap(f"select count(*) as n from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({r.ra},{r.dec},{60/3600.}))"); b=tap(f"select count(*) as n from gaiadr4.gaia_source_environment where 1=contains(point(ra,dec),circle({r.ra},{r.dec},0.25))"); c=tap(f"select source_id,parent_source_id,distance(point({r.ra},{r.dec}),point(ra,dec))*3600 as sep,matched_to_parent,phot_g_mean_mag,parallax,pmra,pmdec from gaiadr4.gaia_source_environment where 1=contains(point(ra,dec),circle({r.ra},{r.dec},{5/3600.}))")
    f=lambda x: int(x.n.iloc[0]) if not isinstance(x,str) else -1; R.append((t,sv,f(a),f(b),len(c) if not isinstance(c,str) else -1)); pd.DataFrame(R,columns=['tic','saved60','archive60','env_quarter_deg','env_5arcsec']).to_csv('/home/claude/skeptic3/data_f/env_ctl.csv',index=False)
    print(t,'stars within 60": saved',sv,'archive now',f(a),'| environment entries within 0.25 deg',f(b),'| within 5":',R[-1][4],'' if isinstance(c,str) or not len(c) else '; '.join(f"{x.sep:.2f}\" G {x.phot_g_mean_mag:.1f}" for x in c.sort_values('sep').itertuples()),flush=True)
print('done')
