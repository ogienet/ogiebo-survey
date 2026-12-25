# Ogiebo-2 (TIC 393946979): orbit fit to the published LAMOST medium-resolution velocities (Zhang et al. 2022, ApJS 258, 26, table 4), clock fixed by the transits
import numpy as np, pandas as pd, emcee, sys
P,T0=1.1201499,2459727.35662; Ms,eMs=0.93,0.05     # period and mid-transit from TESS (this work), star mass from Gaia
z=pd.read_csv('zhang.csv'); kj=lambda M:28.4329*(P/365.25)**(-1/3)*M**(-2/3)/1000   # km/s per Jupiter mass
E_=(T0-z.BJDmid.mean())/P; print('exposures',len(z),'nights',z.LMJD.nunique(),'phase error of the clock at the LAMOST dates: %.4f'%(np.hypot(0.00059,abs(E_)*1.1e-6)/P)); z['ph']=((z.BJDmid-T0)/P+0.5)%1-0.5
def data(col,arm,snr):
    m=z['RV%s%s'%(col,arm)].notna()&(z['SNR'+arm]>snr); q=z[m]; return q['RV%s%s'%(col,arm)].values,q['e_RV%s%s'%(col,arm)].values,q.ph.values,q.LMJD.values,q.BJDmid.values
def loglike(K,g,lj,ln,V,common=True):
    # V: list of (v,e,ph,night,arm); night offsets shared by both arms (common) are integrated analytically
    v=np.concatenate([a[0]-g[i] for i,a in enumerate(V)]); e=np.concatenate([a[1] for a in V]); p=np.concatenate([a[2] for a in V]); n=np.concatenate([a[3]+(0 if common else 100000*i) for i,a in enumerate(V)]); j=np.concatenate([np.full(len(a[0]),np.exp(lj[i])) for i,a in enumerate(V)])
    r=v+K*np.sin(2*np.pi*p); s2=e**2+j**2; L=0; S=np.exp(2*ln)
    for u in np.unique(n):
        k=n==u; w=1/s2[k]; A=w.sum(); B=(w*r[k]).sum(); L+=-0.5*((w*r[k]**2).sum()-B*B*S/(1+S*A))-0.5*np.log(s2[k]).sum()-0.5*np.log(1+S*A)
    return L
def fit(V,common=True,n=4000,seed=1,shift=0.0):
    V=[(a[0],a[1],((a[2]+shift+0.5)%1)-0.5,a[3]) for a in V]; na=len(V)
    def lp(p):
        K,g,lj,ln=p[0],p[1:1+na],p[1+na:1+2*na],p[-1]
        if abs(K)>15 or (np.abs(g+52.5)>8).any() or (lj<-3.5).any() or (lj>1.5).any() or not(-3.5<ln<1.5): return -np.inf
        return loglike(K,g,lj,ln,V,common)
    rng=np.random.default_rng(seed); nd=2+2*na; p0=np.array([np.r_[rng.normal(0,.3),[np.average(a[0],weights=1/a[1]**2) for a in V]+rng.normal(0,.05,na),rng.normal(-1.5,.3,na),rng.normal(-1.0,.3)] for _ in range(6*nd)])
    s=emcee.EnsembleSampler(6*nd,nd,lp); s.run_mcmc(p0,n,progress=False); return s.get_chain(discard=n//3,flat=True)
def show(nm,c):
    K=c[:,0]; q=np.percentile(K,[50,16,84,2.5,97.5,0.135,99.865]); rng=np.random.default_rng(3); M=K/kj(1.0)/(rng.normal(Ms,eMs,len(K))**(-2/3)); m=np.percentile(M,[50,16,84,97.5,99.865]); print(f"{nm}: K={q[0]:+.2f} [{q[1]:+.2f},{q[2]:+.2f}] km/s, 95% {q[3]:+.2f}..{q[4]:+.2f}, 99.7% {q[5]:+.2f}..{q[6]:+.2f} | mass {m[0]:+.1f} [{m[1]:+.1f},{m[2]:+.1f}] MJ, 97.5% limit {m[3]:.1f}, 3-sigma limit {m[4]:.1f} MJ | P(K>0)={np.mean(K>0):.3f} | night scatter {np.exp(np.median(c[:,-1])):.2f} km/s",flush=True); return q,m
if __name__=='__main__':
    print('1 Jupiter mass = %.0f m/s'%(1000*kj(Ms)))
    for col in ('abs','obs'):
        for snr in (5,8):
            B,R=data(col,'B',snr),data(col,'R',snr); show(f'RV{col} S/N>{snr} blue arm  n={len(B[0])}',fit([B])); show(f'RV{col} S/N>{snr} red arm   n={len(R[0])}',fit([R])); show(f'RV{col} S/N>{snr} both arms, shared night offsets',fit([B,R])); show(f'RV{col} S/N>{snr} both arms, separate night offsets',fit([B,R],common=False))
