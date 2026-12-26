# (A) main-sequence ridge from nearby stars; line-of-sight extinction; (B) RV error vs control
import sys; sys.path.insert(0,'/home/claude/skeptic8/code')
from gaia_nb import tap,B
import pandas as pd, numpy as np, os, concurrent.futures as cf
T=pd.read_csv(B+'targets_ref.csv')
q1="select top 9000 source_id,phot_g_mean_mag,bp_rp,phot_rp_mean_mag,parallax,mh,teff from gaiadr4.gaia_source where parallax>12.5 and parallax_over_error>100 and bp_rp between 0.65 and 2.2 and ruwe<1.15 and phot_g_mean_mag>7 and abs(b)>10"
q2="select top 6000 g.source_id,g.phot_g_mean_mag,g.teff,g.radial_velocity_error,a.grvs_mag,a.rv_nb_transits,a.radial_velocity_single_error,a.rvs_spec_sig_to_noise from gaiadr4.all_source_rvs as a join gaiadr4.gaia_source as g using (source_id) where g.random_index between 60000000 and 200000000 and g.phot_g_mean_mag between 13.9 and 16.1 and g.teff between 4300 and 6100 and g.logg>4.1 and a.radial_velocity_single_error is not null"
def hp(ra,dec,lv):
    from astropy_healpix import HEALPix; import astropy.units as u; from astropy.coordinates import SkyCoord
    c=SkyCoord(ra*u.deg,dec*u.deg).galactic; return int(HEALPix(nside=2**lv,order='nested').lonlat_to_healpix(c.l,c.b))
q3="select top 3 * from gaiadr4.total_galactic_extinction_map_opt"
with cf.ThreadPoolExecutor(3) as ex: a,b,c=ex.map(tap,[q1,q2,q3])
for n,x in (('ms',a),('rverr',b),('ext',c)):
    if isinstance(x,str): print(n,x[:300])
    else: x.to_csv(f'{B}gaia/ctl_{n}.csv',index=False); print(n,x.shape)
print(c.T if not isinstance(c,str) else '')
