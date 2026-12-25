# use the 59 noisy Gaia RVS epoch spectra together: likelihood of (gamma, K) at the transit ephemeris
import sys, zipfile, io, numpy as np, pandas as pd, time
sys.path.insert(0,'/home/claude'); from vetlib import *
c0=299792.458
def template(teff,logg,n=3):
    q=f"""SELECT TOP 40 g.source_id,g.teff,g.logg,g.mh,g.grvs_mag,g.rvs_spec_sig_to_noise AS sn,g.vbroad,g.radial_velocity AS rv FROM gaiadr4.gaia_source AS g WHERE g.grvs_mag BETWEEN 7.0 AND 9.0 AND g.teff BETWEEN {teff-70} AND {teff+70} AND g.logg BETWEEN {logg-0.15} AND {logg+0.15} AND g.mh BETWEEN -0.25 AND 0.15 AND g.rvs_spec_sig_to_noise>250 AND g.random_index<800000000"""
    d=tapdf(q).sort_values('sn',ascending=False); return d
def getspec(sid):
    d=gaia_product(sid,'MEAN_SPECTRUM_RVS'); 
    return None if d is None else (d.wavelength.values.astype(float),d.flux.values.astype(float),d.flux_error.values.astype(float))
def load_epochs(fz):
    z=zipfile.ZipFile(fz); E=[]
    for n in z.namelist():
        d=pd.read_csv(io.BytesIO(z.read(n))); E.append((int(d.transit_id.iloc[0]),d.wavelength.values.astype(float),d.flux.values.astype(float),d.flux_error.values.astype(float)))
    return E
if __name__=='__main__':
    T=template(5240,4.5); print(T.head(6).to_string())
    for s in T.source_id.values[:5]:
        x=getspec(s)
        if x is None: continue
        w,f,e=x; k=np.isfinite(f); mins=[(l,round(float(w[k][np.argmin(np.where(np.abs(w[k]-l)<0.6,f[k],9))]),3)) for l in (850.035,854.444,866.452)]; print(s,'line minima (vacuum rest)',mins,'depth',round(1-np.nanmin(f),2)); np.savez(f'/home/claude/belt/work/tmpl_{s}.npz',w=w,f=f)
