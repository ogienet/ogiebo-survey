# head-to-head on the Gaia RVS epoch spectra: one steady star (planet case) against two equal stars circling each other every 2P (the main impostor)
# usage: twin2.py belt|first TIC...
import sys, os; which=sys.argv[1]; base={'belt':'/home/claude/belt','east':'/home/claude/east','first':'/home/claude','last2':'/home/claude/last2'}[which]; os.chdir(base); sys.path.insert(0,base); ids=[int(x) for x in sys.argv[2:]]; sys.argv=sys.argv[:1]
import numpy as np, pandas as pd; from rvbatch import *
c0_=299792.458
def spectra(t,f,g,mult):
    E=load_epochs(f'work/rvs_{t}.zip'); r=gaia_product(int(f.dr4),'EPOCH_PARAMETERS_RVS_SINGLE'); tt=dict(zip(r.transit_id.astype(int),r.obs_time_rv.values.astype(float)+2455197.5-2457000.0))
    T=[np.load(f'work/tmpl_{s}.npz') for s in tset(f.teff,f.logg)]; w0=T[0]['w']; tf=np.nanmean([np.interp(w0,x['w'][np.isfinite(x['f'])],x['f'][np.isfinite(x['f'])]) for x in T],axis=0); D=[]
    for tid,w,fl,e in E:
        if tid not in tt or not np.isfinite(tt[tid]): continue
        k=np.isfinite(fl)&np.isfinite(e)&(w>846.8)&(w<869.2); w,fl,e=w[k],fl[k],e[k]; k=np.abs(fl-np.median(fl))<6*np.median(e); w,fl,e=w[k],fl[k],e[k]; D.append((tt[tid],w,fl,e))
    return D,w0,tf
def lnl(D,w0,tf,P,T0,Ks,Gs,twin):
    V=np.arange(-420,421,3.0); best=np.full((len(Ks),len(Gs)),0.0)
    for t,w,fl,e in D:
        ph=((t-T0)/P)%1; x=(w-858)/12; M=np.array([np.interp(w/(1+v/c0_),w0,tf) for v in V]); d=fl/e
        def at(v): j=(v-V[0])/3; i=int(np.clip(np.floor(j),0,len(V)-2)); q=j-i; return (1-q)*M[i]+q*M[i+1]
        for a,K in enumerate(Ks):
            dv=-K*np.sin(2*np.pi*ph)
            for b,g in enumerate(Gs):
                m=0.5*(at(g+dv)+at(g-dv)) if twin else at(g+dv)
                A0=m/e; A1=m*x/e; s00=A0@A0; s01=A0@A1; s11=A1@A1; b0=A0@d; b1=A1@d; det=s00*s11-s01*s01; best[a,b]+=0.5*(s11*b0*b0-2*s01*b0*b1+s00*b1*b1)/det
    return best
F2=F; out=[]
for t in ids:
    if not fetch(t)[1]: print(t,'no spectra'); continue
    f=F.loc[t]; g=G.loc[t]; D,w0,tf=spectra(t,f,g,1); Gs=np.arange(-160,161,4.0); M=f.mfl if np.isfinite(f.mfl) else 0.8
    S=lnl(D,w0,tf,g.P,g.t0,[0.0],Gs,False); s0=S.max(); flat=np.median(S); K0=212.9*(2*M/(2*g.P))**(1/3)/2; Ks=K0*np.arange(0.76,1.30,0.06); W=lnl(D,w0,tf,2*g.P,g.t0,Ks,Gs,True); i=np.unravel_index(W.argmax(),W.shape)
    r=dict(tic=t,n=len(D),strength=s0-flat,Kexp=K0,twin_best=W.max()-s0,K_best=Ks[i[0]],g_best=Gs[i[1]],v0=Gs[S.argmax()]); out.append(r); print(f"{t} P={g.P:.4f} spectra {len(D)} | one steady star beats no star by {r['strength']:.0f} | equal pair every {2*g.P:.3f} d should swing +-{K0:.0f} km/s; best such pair is {r['twin_best']:+.1f} in lnL against one steady star (K {r['K_best']:.0f})",flush=True)
fn='work/twin2.csv'; o=pd.DataFrame(out)
if os.path.exists(fn): q=pd.read_csv(fn); o=pd.concat([q[~q.tic.isin(o.tic)],o])
o.to_csv(fn,index=False)
