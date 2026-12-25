import sys; sys.path.insert(0,'/home/claude/skeptic2/code')
from gaia_nb import tap,T,B
import pandas as pd, numpy as np
r=pd.read_csv(B+'gaia/tab_all_source_rvs.csv').set_index('source_id')
for t in T:
    q=r.loc[int(t['gaia_dr4'])]
    print(t['tic'],'grvs',q.grvs_mag,q.external_apparent_grvs,'meth',q.rv_single_method_used,'n',q.rv_nb_transits,'err',q.radial_velocity_single_error,'S/N',q.rvs_spec_sig_to_noise,'outl',q.rv_single_outlier_probability)
a=tap("select top 1500 a.source_id,a.grvs_mag,a.rv_nb_stat_transits,a.rv_std_dev,a.rv_std_dev_robust,a.rv_mean_of_errors,a.rv_mean_of_errors_robust,a.rv_mad,a.rv_uwe,a.rv_uwe_robust,a.rv_amplitude_robust,a.radial_velocity_single_error,g.teff,g.phot_g_mean_mag,g.phot_variable_flag from gaiadr4.all_source_rvs as a join gaiadr4.gaia_source as g using (source_id) where g.random_index between 0 and 60000000 and g.phot_g_mean_mag between 13.9 and 14.95 and g.teff between 4900 and 5700 and g.logg>4.2 and a.rv_nb_stat_transits>25")
if isinstance(a,str): print(a)
else:
    a.to_csv(B+'gaia/rvs_control.csv',index=False); print(len(a)); a['mr']=a.rv_mad/a.rv_mean_of_errors; a['sr']=a.rv_std_dev_robust/a.rv_mean_of_errors_robust
    for lo,hi in [(13.9,14.2),(14.2,14.5),(14.5,14.95)]:
        k=a[(a.phot_g_mean_mag>lo)&(a.phot_g_mean_mag<=hi)]
        print(lo,hi,len(k),'MAD pct',np.nanpercentile(k.rv_mad,[5,16,50,84,95,99]).round(1),'MAD/err',np.nanpercentile(k.mr,[5,16,50,84,95,99]).round(2),'stdrob',np.nanpercentile(k.rv_std_dev_robust,[5,16,50,84,95,99]).round(1),'uwe_rob',np.nanpercentile(k.rv_uwe_robust,[5,16,50,84,95,99]).round(2))
