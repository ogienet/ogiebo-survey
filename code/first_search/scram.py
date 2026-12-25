# how often does noise alone give the same improvement? same spectra, random orbital phases
import sys, numpy as np; from twin import lnl; from rvbatch import *; from concurrent.futures import ProcessPoolExecutor
def fast(V,L,p,mode,Ks,Gs):
    ok=np.isfinite(p); p=p[ok]; l=L[ok]; dV=V[1]-V[0]; best=(-1e9,)
    X=lambda v: (lambda i: np.where((i>=0)&(i<len(V)),l[np.arange(len(l))[:,None],np.clip(i,0,len(V)-1)],l.min()))(np.round((v-V[0])/dV).astype(int))
    for k in Ks:
        dv=-k*np.sin(2*np.pi*p); a=X(Gs[None,:]+dv[:,None])
        if mode=='sb2': a=np.logaddexp(a,X(Gs[None,:]-dv[:,None]))-np.log(2)
        s=a.sum(0); j=s.argmax()
        if s[j]>best[0]: best=(s[j],k,Gs[j])
    return best
if __name__=='__main__':
    N=400; rng=np.random.default_rng(1)
    for a in sys.argv[1:]:
        t=int(a); f=F.loc[t]; g=G.loc[t]; Gs=np.arange(-150,151,3.0); V,L,p1=run(t,f'work/rvs_{t}.zip',int(f.dr4),g.P,g.t0,tset(f.teff,f.logg)); V,L,p2=run(t,f'work/rvs_{t}.zip',int(f.dr4),2*g.P,g.t0,tset(f.teff,f.logg))
        for nm,mode,p,Ks in (('same period, one star','sb1',p1,np.arange(-140,141,4.0)),('twice, one star','sb1',p2,np.arange(-140,141,4.0)),('twice, twins','sb2',p2,np.arange(0,161,4.0))):
            s0=fast(V,L,p,'sb1',[0],Gs)[0]; r=fast(V,L,p,mode,Ks,Gs); q=np.isfinite(p); z=[]
            for i in range(N): pp=p.copy(); pp[q]=rng.uniform(-.5,.5,q.sum()); z.append(fast(V,L,pp,mode,Ks,Gs)[0]-s0)
            z=np.array(z); print(f"{t} {nm}: gain {r[0]-s0:.1f} at K={r[1]:.0f}; noise gives that or more in {100*(z>=r[0]-s0).mean():.1f}% of {N} scrambles (noise median {np.median(z):.1f}, 95% {np.percentile(z,95):.1f}, max {z.max():.1f})",flush=True)
