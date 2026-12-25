# brightness excess of the seen star for both dust values, and what its metallicity alone would explain
import sys, io, contextlib; sys.path.insert(0,'/home/claude/skeptic3/code16'); from blend import *
with contextlib.redirect_stdout(io.StringIO()): from lumb import ridge, ms_
for tic in EP:
    g=GR.loc[tic]; a=AP[TG[tic][2]]; out=[]
    for lab,E in (('map',EBV[tic]),('Gaia',float(a.ebpminrp_gspphot)/1.25)):
        AG=2.45*E if lab=='map' else float(a.ag_gspphot); c=g.bp_rp-(1.25*E if lab=='map' else float(a.ebpminrp_gspphot)); MG=g.phot_g_mean_mag+5*np.log10(g.parallax/100)-AG; m,p,k=ridge(c); q=k[np.isfinite(k.mh)&(np.abs(k.MG-m)<.6)]
        if len(q)>30: s=np.polyfit(q.mh,q.MG-m,1); pred=np.polyval(s,g.mh)
        else: s=(np.nan,);pred=np.nan
        out.append(f"{lab}: E(B-V) {E:.2f} A_G {AG:.2f} colour {c:.2f} M_G {MG:.2f} -> {m-MG:+.2f} mag above the main sequence (5-95% of ordinary stars {p[0]:+.2f}..{p[3]:+.2f}); metals [{g.mh:+.2f}] explain {-pred:+.2f}")
    print(f"{tic}: Teff {a.teff_gspphot:.0f} R {NOM[tic][1]:.2f} logg {a.logg_gspphot:.2f}\n    "+'\n    '.join(out),flush=True)
