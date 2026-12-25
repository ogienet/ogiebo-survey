import sys; sys.path.insert(0,'/home/claude/skeptic2/code')
from gaia_nb import tap
import pandas as pd, numpy as np
O='/home/claude/skeptic3/data/'; pd.set_option('display.width',260); pd.set_option('display.max_columns',80); pd.set_option('display.max_rows',400)
def show(n,r,k=None):
    print('\n##',n); 
    if isinstance(r,str): print('ERR',r[:400]); return
    r.to_csv(O+n+'.csv',index=False); print(r.shape); x=r.T; x=x[x.notna().any(axis=1)]; print(x.to_string()[:9000])
show('t1493_near',tap("select source_id,winning_source_id_astro,winning_source_id_phot,astrometry_origin,g_photometry_origin,colour_origin,ra,dec,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,phot_g_n_obs,phot_bp_n_obs,ruwe,astrometric_params,astrometric_matched_transits,ipd_frac_multi_peak,ipd_frac_high_gof,blended,phot_proc_flag,unreliable_g_photometry,distance(point(139.328782,24.316009),point(ra,dec))*3600 as sep from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle(139.328782,24.316009,0.003))"))
r=tap("select table_name from TAP_SCHEMA.tables where table_name like 'gaiadr4.%'"); print(sorted(r.table_name) if hasattr(r,'table_name') else r)
