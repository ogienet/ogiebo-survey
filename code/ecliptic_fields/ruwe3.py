from gaia import tapdf; import pandas as pd
pd.set_option('display.width',250); pd.set_option('display.max_columns',60)
for t,s,ra,dec in ((1400001899,1333675826031292288,260.720860,32.081070),(29289821,1383960959534694912,237.826706,41.713281),(236012409,1307717009334590080,251.554957,28.255158),(116246863,1345174965310940160,267.797076,41.229109)):
    d=tapdf(f"SELECT source_id,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_mag AS g,bp_rp,astrometric_chi2_al/(astrometric_n_good_obs_al-5) AS c2,ipd_frac_multi_peak AS mpk,ipd_gof_harmonic_amplitude AS ipd,astrometry_origin,teff,DISTANCE(POINT(ra,dec),POINT({ra},{dec}))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},0.0075)) ORDER BY sep"); print(t); print(d.round(3).to_string())
