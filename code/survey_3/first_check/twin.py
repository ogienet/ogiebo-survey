# test orbits at the trial period and at twice the period, single- and double-lined, on the Gaia epoch spectra
import sys, pandas as pd, numpy as np; from rvbatch import *
def lnl(V,L,ph1,mode,Ks,Gs):
    best=(-1e9,)
    ok=np.isfinite(ph1); p=ph1[ok]; l=L[ok]
    for k in Ks:
        dv=-k*np.sin(2*np.pi*p)
        for g in Gs:
            a=np.array([np.interp(g+d,V,x) for d,x in zip(dv,l)])
            if mode=='sb2': b=np.array([np.interp(g-d,V,x) for d,x in zip(dv,l)]); a=np.logaddexp(a,b)-np.log(2)   # either star may dominate the match at a given epoch
            s=a.sum()
            if s>best[0]: best=(s,k,g)
    return best
import os
fn='work/twin.csv'; Rw=pd.read_csv(fn).to_dict('records') if os.path.exists(fn) else []
for t in map(int,sys.argv[1:]):
    f=F.loc[t]; g=G.loc[t]; ok=fetch(t)[1]
    if not ok: print(t,'no spectra'); continue
    out=[]; Gs=np.arange(-150,151,3.0)
    V,L,p=run(t,f'work/rvs_{t}.zip',int(f.dr4),g.P,g.t0,tset(f.teff,f.logg)); s0=lnl(V,L,p,'sb1',[0],Gs); a=lnl(V,L,p,'sb1',np.arange(-120,121,4.0),Gs)
    V,L,p2=run(t,f'work/rvs_{t}.zip',int(f.dr4),2*g.P,g.t0,tset(f.teff,f.logg)); b=lnl(V,L,p2,'sb1',np.arange(-140,141,4.0),Gs); c=lnl(V,L,p2,'sb2',np.arange(0,161,4.0),Gs)
    print(f"{t} n={np.isfinite(p).sum()} | steady star lnL 0 at v={s0[2]:.0f} | same period: +{a[0]-s0[0]:.1f} (K={a[1]:.0f}) | twice the period, one star: +{b[0]-s0[0]:.1f} (K={b[1]:.0f}) | twice, twin stars: +{c[0]-s0[0]:.1f} (K={c[1]:.0f})",flush=True)
    Rw=[x for x in Rw if x['tic']!=t]+[dict(tic=t,n=int(np.isfinite(p).sum()),v=s0[2],gain_sb1=a[0]-s0[0],K1=a[1],gain_2P=b[0]-s0[0],K2P=b[1],gain_sb2=c[0]-s0[0],Ktwin=c[1])]; pd.DataFrame(Rw).to_csv(fn,index=False)
