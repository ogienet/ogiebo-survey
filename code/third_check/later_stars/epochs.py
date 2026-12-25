# every Gaia passage near mid-dip, all three bands, with the passages just before and after it (spots versus dip)
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from lc import phase, model, SH, EP
for tic in [int(a) for a in sys.argv[1:]]:
    P,T0,D=EP[tic]; k,b,ar=SH[tic]; g=pd.read_csv(f'{BASE[tic]}gaia/{tic}_EPOCH_PHOTOMETRY.dat'); t=g.g_obs_time.astype(float).values+2455197.5-2457000; o=np.argsort(t); g=g.iloc[o]; t=t[o]; ph=phase(t,P,T0)*24
    y={c:100*(g[f'{c}_flux'].astype(float).values/np.nanmedian(g[f'{c}_flux'].astype(float))-1) for c in ('g','bp','rp')}; s={c:1.4826*np.nanmedian(np.abs(v)) for c,v in y.items()}; e={c:100*g[f'{c}_flux_error'].astype(float).values/np.nanmedian(g[f'{c}_flux'].astype(float)) for c in y}
    m=-100*model(ph/24,P,k,b,ar,45/86400.); print(f"\n{tic}: {len(t)} passages, scatter G {s['g']:.2f}% BP {s['bp']:.2f}% RP {s['rp']:.2f}%, dip {D:.2f} h, model depth in TESS band at mid {-m.min():.2f}%")
    for i in np.where(np.abs(ph)<.52*D)[0]:
        w=[j for j in np.where(np.abs(t-t[i])<25)[0] if np.abs(ph[j])>.55*D]; near=' '.join(f"{t[j]-t[i]:+.2f}d:{y['g'][j]:+.1f}/{y['bp'][j]:+.1f}/{y['rp'][j]:+.1f}" for j in w[:9]); loc={c:np.nanmedian([y[c][j] for j in w]) if w else np.nan for c in y}
        print(f"  BTJD {t[i]:.2f} phase {ph[i]:+.2f} h model {m[i]:+.2f} | G {y['g'][i]:+.2f}({e['g'][i]:.2f}) BP {y['bp'][i]:+.2f}({e['bp'][i]:.2f}) RP {y['rp'][i]:+.2f}({e['rp'][i]:.2f}) | local level G/BP/RP {loc['g']:+.2f}/{loc['bp']:+.2f}/{loc['rp']:+.2f} -> dip below it G {y['g'][i]-loc['g']:+.2f} BP {y['bp'][i]-loc['bp']:+.2f} RP {y['rp'][i]-loc['rp']:+.2f} | others within 25 d (G/BP/RP): {near}")
    q=np.abs(ph)>.55*D; print('  three faintest RP passages outside the dip:',np.sort(y['rp'][q&np.isfinite(y['rp'])])[:4].round(2),' G:',np.sort(y['g'][q])[:4].round(2))
