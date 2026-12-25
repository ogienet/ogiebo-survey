import urllib.request, urllib.parse, io, pandas as pd, numpy as np, concurrent.futures as cf
def tap(q,to=150):
    d=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)).encode()
    try: return pd.read_csv(io.BytesIO(urllib.request.urlopen('https://gea.esac.esa.int/tap-server/tap/sync',data=d,timeout=to).read()))
    except Exception as e: return 'ERR '+str(e)[:100]
q1="select source_id,astrometry_origin,astrometric_params,ruwe,parallax,parallax_error,unreliable_astrometry,tentative_parallax_bias,blended,phot_g_mean_mag from gaiadr4.gaia_source where source_id in (728961709406075008,728961713701299328)"
q2="select top 300 s.phot_g_scanangle_ampl2_over_error as pa,s.astro_scanangle_ampl3_over_error as aa,s.astro_circ_freq_fap as fap,b.ruwe,b.astrometric_gof_al,b.ipd_frac_high_gof,b.ipd_gof_harmonic_amplitude from gaiadr4.gaia_source as b join gaiadr4.spurious_signal as s on s.source_id=b.source_id where b.random_index between 0 and 30000000 and b.phot_g_mean_mag between 14.9 and 15.5 and b.dec>45 and b.phot_g_n_obs>450"
with cf.ThreadPoolExecutor(2) as ex: a,c=ex.map(tap,[q1,q2])
print(a if isinstance(a,str) else a.T.to_string())
if isinstance(c,str): print('control',c)
else:
    print('field control n',len(c))
    for k,v in (('ruwe',1.158),('astrometric_gof_al',5.49),('ipd_frac_high_gof',12),('ipd_gof_harmonic_amplitude',0.5525),('pa',6.761),('aa',11.893),('fap',-14.03)):
        x=c[k].dropna(); print(f"  {k}: TIC 257063503 has {v}; control median {x.median():.2f}, 95th pct {np.percentile(x,95):.2f}; fraction as extreme {np.mean(x<=v) if k=='fap' else np.mean(x>=v):.3f} (n={len(x)})")
