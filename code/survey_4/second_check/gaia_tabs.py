import sys; sys.path.insert(0,'/home/claude/skeptic8/code')
from gaia_nb import tap,T,B
import pandas as pd
ids=','.join(t['gaia_dr4'] for t in T)
tabs=['nss_two_body_orbit','nss_acceleration_astro','nss_non_linear_spectro','nss_multiple_orbits','nss_multiplicity','nss_resolved_pair','nss_vim_fl','rvs_two_body_orbit','rv_constrained_single_systems','rv_constrained_multiple_systems','gaia_exoplanet_candidates','vari_eclipsing_binary','vari_planetary_transit','vari_compact_companion','vari_rad_vel_statistics','vari_rotation_modulation','vari_short_timescale','vari_classifier_result','spurious_signal','optical_pair','ap_xp','xp_summary','all_source_rvs','vari_summary']
for tb in tabs:
    r=tap(f"select * from gaiadr4.{tb} where source_id in ({ids})")
    if isinstance(r,str): print('##',tb,'ERR',r[:200],flush=True); continue
    r.to_csv(f"{B}gaia/tab_{tb}.csv",index=False)
    print('##',tb,r.shape,flush=True)
