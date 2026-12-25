from gaia import tapdf; import pandas as pd
pd.set_option('display.width',250); pd.set_option('display.max_columns',60)
ra,dec=139.328782,24.316009
d=tapdf(f"SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,astrometry_origin,g_photometry_origin,DISTANCE(POINT(ra,dec),POINT({ra},{dec}))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},0.012)) ORDER BY sep"); print(d.to_string())
for tb in ('gaiadr4.gaia_source_environment',):
    try:
        c=tapdf(f"SELECT column_name FROM tap_schema.columns WHERE table_name='{tb}'"); print(tb,list(c.column_name))
        d=tapdf(f"SELECT * FROM {tb} WHERE source_id IN (687481568096635008,687481568096635009)").T; print(d.dropna(how='all').to_string()[:5000])
    except Exception as e: print(tb,repr(e)[:200])
