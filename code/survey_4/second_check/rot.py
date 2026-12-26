# rotation periods from ZTF (g+r) and TESS, compared with P and 2P; stellar companions this close should force synchronous rotation
import sys; sys.path.insert(0,'/home/claude/skeptic8/code')
import numpy as np, pandas as pd, warnings, os; warnings.filterwarnings('ignore')
from astropy.timeseries import LombScargle
B='/home/claude/skeptic8/'; T=pd.read_csv(B+'targets_ref.csv'); sel=[int(a) for a in sys.argv[1:]] or list(T.tic)
def raw(tic):
    out=[]; z=pd.read_pickle(f"{B}ztf/{tic}.pkl"); fc=[c for c in z.columns if 'filt' in c.lower()][0]
    for fid in (1,2):
        for k in z[(z.sep<1.8)&(z[fc]==fid)].itertuples():
            lc=k.lightcurve; h,m,e,c=[np.asarray(lc[a]) if isinstance(lc,dict) else np.array([q[a] for q in lc]) for a in ('hmjd','mag','magerr','catflags')]
            ok=(c<32768)&np.isfinite(m)
            if ok.sum()<40: continue
            t=h[ok].astype(float)+2400000.5-2457000+69.184/86400; f=10**(-0.4*(m[ok]-np.median(m[ok])))
            # remove season medians
            s=np.floor((t-t.min())/365.25*1.0)
            for u in np.unique(s): f[s==u]/=np.median(f[s==u])
            out.append(np.c_[t,f,e[ok]*0.921])
    return np.vstack(out)
for t in T[T.tic.isin(sel)].itertuples():
    P,T0,D=t.period_d,t.epoch_btjd,t.duration_h/24
    try: a=raw(t.tic)
    except Exception: print(t.tic,'no ZTF series long enough'); continue
    k=(np.abs(((a[:,0]-T0+P/2)%P)-P/2)>0.6*D)&(np.abs(a[:,1]-1)<0.08); a=a[k]
    f=np.arange(1/60.,0.93,1/40000.); p=LombScargle(a[:,0],a[:,1],a[:,2]).power(f); i=np.argsort(p)[::-1]; pk=[]
    for j in i:
        if all(abs(f[j]-g)>0.004 for g in pk): pk.append(f[j])
        if len(pk)==5: break
    ls=LombScargle(a[:,0],a[:,1],a[:,2]); s=np.std(a[:,1]); n=len(a)
    amp=lambda g: 100*np.sqrt((ls.model_parameters(g)[1:]**2).sum())
    fap=ls.false_alarm_probability(p.max(),maximum_frequency=0.93)
    print(f"TIC {t.tic} P={P:.4f} 2P={2*P:.4f}  ZTF n={n}: "+', '.join(f'{1/g:.3f}d({float(ls.power(g)):.3f},{amp(g):.2f}%)' for g in pk)+f"  FAP={fap:.1e} | at P: {amp(1/P):.2f}%  at 2P: {amp(0.5/P):.2f}% (noise {100*s*np.sqrt(2/n):.2f}%)",flush=True)
