# Gaia source-environment (image analysis) entries around all 39 stars: which stars were analysed, and what was found close to them
import sys; sys.dont_write_bytecode=True; sys.path.insert(0,'/home/claude/skeptic2/code'); sys.path.insert(0,'/home/claude/skeptic3/code16')
from gaia_nb import tap
import pandas as pd, numpy as np
from final import ORD16,ORD7,NM
i=dict(gaia_dr4='int64',tic='int64'); T=pd.concat([pd.read_csv(f'/home/claude/{d}/targets_ref.csv',dtype=i) for d in ('skeptic','skeptic2')]).drop_duplicates('tic',keep='last').set_index('tic')
ALL=ORD16+ORD7+[308025598,116246863,115967979,29289821,274928255,85461306,157365014]+[5672515,73487492,201041230,129864050,76039948,186384634,388135363,236960962,440825607]
ids={int(T.loc[t].gaia_dr4):t for t in ALL}; print(len(ALL),'stars',len(ids),'ids')
q=tap("select * from gaiadr4.gaia_source_environment where parent_source_id in ("+','.join(map(str,ids))+")")
if isinstance(q,str): print('ERR',q[:400]); sys.exit()
q['tic']=q.parent_source_id.map(ids); q.to_csv('/home/claude/skeptic3/data_f/env39_parent.csv',index=False); print(len(q),'entries; stars analysed:',q.tic.nunique())
c=['tic','source_id','distance_to_parent_source','matched_to_parent','parent_env_flag','phot_g_mean_mag','parallax','parallax_error','pmra','pmdec','astrometric_n_obs','astrometry_origin','matched']; print(q[c].sort_values(['tic','distance_to_parent_source']).round(3).to_string(index=False))
m=tap("select source_id,astrometry_origin,winning_source_id_astro,ruwe,phot_g_mean_mag from gaiadr4.gaia_source where source_id in ("+','.join(map(str,ids))+")")
if not isinstance(m,str): m['tic']=m.source_id.map(ids); print(m.astrometry_origin.value_counts().to_dict()); print(m[(m.astrometry_origin!='gaia_source')|(m.winning_source_id_astro!=m.source_id)][['tic','source_id','astrometry_origin','winning_source_id_astro','ruwe','phot_g_mean_mag']].to_string(index=False)); m.to_csv('/home/claude/skeptic3/data_f/origin39.csv',index=False)
