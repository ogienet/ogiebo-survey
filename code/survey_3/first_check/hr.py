# how bright is the host for its colour? compare with single main-sequence stars nearby in Gaia DR4 (solar neighbourhood locus built from the archive)
import sys, numpy as np, pandas as pd, os; from gaia import tapdf
fn='/home/claude/belt/work/ms_locus.csv'
if not os.path.exists(fn):
    q="SELECT TOP 60000 bp_rp, phot_g_mean_mag+5*log10(parallax/100) AS mg FROM gaiadr4.gaia_source WHERE parallax>12 AND parallax_over_error>60 AND ruwe<1.15 AND bp_rp BETWEEN 0.5 AND 2.8 AND phot_g_mean_mag BETWEEN 6 AND 15 AND phot_bp_mean_flux_over_error>50"
    d=tapdf(q); d=d[(d.mg<4.0+3.2*(d.bp_rp-0.5)+4.5)&(d.mg>2.0+2.2*(d.bp_rp-0.5))]; b=np.arange(0.5,2.8,0.05); i=np.digitize(d.bp_rp,b); rows=[]
    for k in range(1,len(b)):
        m=d.mg[i==k]
        if len(m)<40: continue
        h,e=np.histogram(m,bins=np.arange(m.quantile(.02),m.quantile(.98),0.08)); pk=e[h.argmax()]+.04; rows.append((b[k-1]+.025,m.median(),pk,m.quantile(.16),m.quantile(.84),len(m)))
    pd.DataFrame(rows,columns=['c','med','peak','p16','p84','n']).to_csv(fn,index=False)
L=pd.read_csv(fn)
def excess(bprp,G,plx,ebv=0.0):
    c=bprp-1.33*ebv; mg=G+5*np.log10(plx/100)-2.5*ebv; return np.interp(c,L.c,L.med)-mg   # positive = brighter than a normal single star
if __name__=='__main__':
    F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); ids=[int(x) for x in sys.argv[1:]] or list(F.index)
    import astropy.units as u; from astropy.coordinates import SkyCoord
    for t in ids:
        f=F.loc[t]
        if pd.isna(f.plx): print(t,'no parallax'); continue
        b=SkyCoord(f.ra*u.deg,f.dec*u.deg).galactic.b.deg; bl=SkyCoord(f.ra*u.deg,f.dec*u.deg).barycentrictrueecliptic.lat.deg; e=[excess(f.bprp4,f.gm,f.plx,x) for x in (0,.05,.1,.2)]
        print(f"{t} P={f.P:.4f} T{f['T']:.1f} bp-rp {f.bprp4:.2f} M_G {f.gm+5*np.log10(f.plx/100):.2f} brighter than single star by {e[0]:.2f} mag (E=0.05: {e[1]:.2f}, 0.1: {e[2]:.2f}, 0.2: {e[3]:.2f}) | R {f.rfl:.2f} Teff {f.teff:.0f} ruwe {f.ruwe:.2f} gal lat {b:.0f} ecl lat {bl:.1f}")
