import sys; sys.path.insert(0,'/home/claude/skeptic4/code')
from gaia_nb import tap,T,B
import pandas as pd, numpy as np
cols="source_id,ra,dec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,parallax,parallax_error,pmra,pmdec,ruwe,teff,logg,mh,ag,distance_gspphot,astrometric_excess_noise,astrometric_gof_al,astrometric_params,ipd_frac_multi_peak,ipd_frac_high_gof,ipd_gof_harmonic_amplitude,ipd_frac_odd_win,radial_velocity,radial_velocity_error,rv_nb_transits,rv_renormalised_gof,phot_variable_flag,phot_variable_best_class,phot_variable_score,blended,phot_g_n_obs,phot_bp_n_obs,phot_rp_n_obs,phot_g_mean_flux_over_error,phot_bp_mean_flux_over_error,phot_rp_mean_flux_over_error,visibility_periods_used,unreliable_astrometry,unreliable_g_photometry"
out=[]
for t in T:
    q=f"select {cols}, distance(point({t['ra']},{t['dec']}),point(ra,dec))*3600 as sep from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({t['ra']},{t['dec']},{100/3600.}))"
    r=tap(q)
    if isinstance(r,str): print(t['tic'],r); continue
    r['tic']=t['tic']; out.append(r)
    print(t['tic'],len(r),flush=True)
D=pd.concat(out); D.to_csv(B+'gaia/neighbours.csv',index=False)
