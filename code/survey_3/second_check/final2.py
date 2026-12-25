import sys; sys.path.insert(0,'/home/claude/skeptic4/code')
from gaia_nb import tap,B
import pandas as pd, numpy as np, concurrent.futures as cf
q1="select source_id,astrometry_origin,g_photometry_origin,astrometric_params,ruwe,astrometric_excess_noise,parallax,parallax_error,unreliable_astrometry,tentative_parallax_bias,blended,phot_g_mean_mag,ap_origin from gaiadr4.gaia_source where source_id in (728961709406075008,728961713701299328,1697227249810270080,1026932285406901376)"
q2="select * from gaiadr4.all_source_astrometry where source_id in (728961709406075008,728961713701299328)"
# control for 257063503: faint stars (G 14.9-15.5) that sit 18-32 arcsec from a G 12.0-12.6 star
q3="select top 400 b.source_id,b.phot_g_mean_mag,b.ruwe,b.astrometric_gof_al,b.ipd_frac_high_gof,b.ipd_gof_harmonic_amplitude,s.phot_g_scanangle_ampl2_over_error as pa,s.astro_scanangle_ampl3_over_error as aa,s.astro_circ_freq_fap as fap from (select top 5000 ra,dec,source_id from gaiadr4.gaia_source where random_index between 0 and 260000000 and phot_g_mean_mag between 12.0 and 12.6 and dec>45) as a join gaiadr4.gaia_source as b on distance(point(a.ra,a.dec),point(b.ra,b.dec))<32./3600. left join gaiadr4.spurious_signal as s on s.source_id=b.source_id where b.phot_g_mean_mag between 14.9 and 15.5 and distance(point(a.ra,a.dec),point(b.ra,b.dec))>18./3600."
with cf.ThreadPoolExecutor(3) as ex: a,b,c=ex.map(tap,[q1,q2,q3])
print(a.T.to_string() if not isinstance(a,str) else a[:300])
if not isinstance(b,str): print(b[[x for x in b.columns if any(k in x for k in ('source_id','ruwe','param','parallax','origin','gof','valid','flag','chi2'))]].T.to_string()[:2500])
else: print(b[:300])
if isinstance(c,str): print('control',c[:300])
else:
    c.to_csv(B+'gaia/ctl_near.csv',index=False); print('control n',len(c))
    for k,v in (('ruwe',1.158),('astrometric_gof_al',5.49),('ipd_frac_high_gof',12),('ipd_gof_harmonic_amplitude',0.5525),('pa',6.761),('aa',11.893),('fap',-14.03)):
        x=c[k].dropna(); print(f"  {k}: target {v}; control median {x.median():.2f}, 95th pct {np.percentile(x,95):.2f} ; fraction of controls as extreme {np.mean(x<=v) if k=='fap' else np.mean(x>=v):.3f} (n={len(x)})")
