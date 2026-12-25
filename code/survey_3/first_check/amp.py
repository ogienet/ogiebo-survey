# template-amplitude test: scale of the TESS-shaped dip in every band, and for odd / even orbits
import numpy as np, pandas as pd, batman, sys, pickle, os; from scipy.optimize import minimize
from vetlib import ph, gaia_epoch, box; from stageC2 import getz, series
LDT=lambda teff: {'T':[0.33,0.24] if teff>5500 else ([0.38,0.21] if teff>4900 else [0.44,0.18])}
def bat(x,P,b,rho,k,u,exp,ss):
    pm=batman.TransitParams(); a=(rho*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3); pm.ecc=0;pm.w=90;pm.limb_dark='quadratic';pm.t0=0;pm.per=P;pm.rp=k;pm.a=a;pm.inc=np.degrees(np.arccos(min(b/a,0.99999)));pm.u=u
    return batman.TransitModel(pm,np.asarray(x,float),supersample_factor=ss,exp_time=exp,max_err=1.0,nthreads=1).light_curve(pm)-1
def tess_fit(npz,P,t0,teff,verbose=True):
    Z=np.load(npz); t,y,w,sec=Z['t'],Z['y'],Z['w'],Z['sec']; u=LDT(teff)['T']; D=[]
    for s in np.unique(sec):
        k=sec==s; cad=np.median(np.diff(t[k])); D.append((t[k],y[k],w[k],cad,max(3,int(round(cad*480))|1),int(s)))
    def m2(p,ret=False):
        dP,dT,b,lr,k=p; 
        if not(0<=b<1.6 and 0<k<0.6 and -2.5<lr<3.5) or b>1+k: return 1e12
        c=0
        for tt,yy,ww,cad,ss,s in D:
            x=ph(tt,P+dP*1e-5,t0+dT*1e-3); q=np.abs(x)<min(0.16,0.3*P); c+=np.sum(ww[q]*(yy[q]-bat(x[q],P,b,np.exp(lr),k,u,cad,ss))**2)
        return c
    best=None
    for b0,k0 in ((0.1,0.12),(0.6,0.13),(0.9,0.15),(1.05,0.25)):
        r=minimize(m2,[0,0,b0,0.4,k0],method='Nelder-Mead',options=dict(maxiter=1500,xatol=1e-4,fatol=0.02,adaptive=True))
        if best is None or r.fun<best.fun: best=r
    # planet-like restricted fit: k<0.2 with stellar density near main sequence is judged by the caller
    return best,D,u
def amps(tic,npz,P,t0,teff,dr4,verbose=True,rho_prior=None):
    best,D,u=tess_fit(npz,P,t0,teff); dP,dT,b,lr,k=best.x; P2=P+dP*1e-5; T2=t0+dT*1e-3; rho=np.exp(lr); out=dict(tic=tic,P=P2,t0=T2,b=b,rho=rho,k=k)
    def scale(tt,yy,ww,cad,ss,sel=None):
        x=ph(tt,P2,T2); q=np.abs(x)<min(0.16,0.3*P); 
        if sel is not None: q&=sel
        m=bat(x[q],P,b,rho,k,u,cad,ss); A=np.vstack([m,np.ones(q.sum())]).T; W=ww[q]; C=np.linalg.inv((A*W[:,None]).T@A); c=C@((A*W[:,None]).T@yy[q]); return c[0],np.sqrt(C[0,0])
    def comb(L): 
        L=[z for z in L if np.isfinite(z[0]) and z[1]>0]; w=np.array([1/z[1]**2 for z in L]); v=np.array([z[0] for z in L]); return (v*w).sum()/w.sum(),1/np.sqrt(w.sum())
    odd=[];eve=[];secd=[]
    for tt,yy,ww,cad,ss,s in D:
        n=np.round((tt-T2)/P2).astype(int); 
        try: odd.append(scale(tt,yy,ww,cad,ss,n%2==1)); eve.append(scale(tt,yy,ww,cad,ss,n%2==0))
        except Exception: pass
        x=ph(tt,P2,T2+P2/2); q=np.abs(x)<min(0.16,0.3*P); m=bat(x[q],P,b,rho,k,u,cad,ss); A=np.vstack([m,np.ones(q.sum())]).T; W=ww[q]; C=np.linalg.inv((A*W[:,None]).T@A); c=C@((A*W[:,None]).T@yy[q]); secd.append((c[0],np.sqrt(C[0,0])))
    out['odd'],out['even'],out['sec']=comb(odd),comb(eve),comb(secd); d0=-bat(np.array([0.0]),P,b,rho,k,u,1e-4,1)[0]; out['depth0']=d0
    z=getz(tic)
    for fid,bn in ((1,'g'),(2,'r'),(3,'i')):
        q=series(z,fid) if z is not None else None
        if q is None: continue
        X,F,E=q; x=ph(X,P2,T2); o=np.abs(x)>0.05; sc=np.std(F[o]); 
        try: out['z'+bn]=scale(X,F,np.full(len(X),1/sc**2),30/86400,1)
        except Exception: pass
    g=gaia_epoch(dr4)
    if g is not None:
        for bn in ('g','bp','rp'):
            f=g[bn+'_flux'].values.astype(float); tt=g.btjd.values if bn=='g' else g[bn+'_obs_time'].values.astype(float)+2455197.5-2457000-19.5/86400; q=np.isfinite(f)&np.isfinite(tt); f=f[q];tt=tt[q]; er=g[bn+'_flux_error'].values.astype(float)[q]/np.median(f); f=f/np.median(f)-1; x=ph(tt,P2,T2); o=np.abs(x)>0.05; s=1.4826*np.median(np.abs(f[o]-np.median(f[o]))); f-=np.median(f[o]); q=np.abs(f)<0.12; W=1/np.maximum(er,s)**2; m=bat(x,P,b,rho,k,u,45/86400,1)
            q&=np.isfinite(W); out['G'+bn]=((W[q]*m[q]*f[q]).sum()/(W[q]*m[q]**2).sum() if (m[q]**2).sum()>0 else np.nan, 1/np.sqrt((W[q]*m[q]**2).sum()) if (m[q]**2).sum()>0 else np.nan); out['G'+bn+'_n']=int((m[q]<-0.3*d0).sum())
    if verbose:
        f=lambda v:'%.2f+-%.2f'%v
        print(f"TIC {tic} P={P2:.7f} T0={T2:.5f} b={b:.2f} rho={rho:.2f} Rp/R*={k:.3f} depth={100*d0:.2f}% | odd {f(out['odd'])} even {f(out['even'])} diff {abs(out['odd'][0]-out['even'][0])/np.hypot(out['odd'][1],out['even'][1]):.1f}s | sec/prim {f(out['sec'])} | "+' '.join(f"{n} {f(out[n])}" for n in('zg','zr','zi','Gg','Gbp','Grp') if n in out)+f" (Gaia in-dip {out.get('Gg_n')})",flush=True)
    return out
if __name__=='__main__':
    for a in sys.argv[1:]:
        tic,P,t0,teff,dr4=a.split(','); amps(int(tic),f'work/ffi_{tic}.npz',float(P),float(t0),float(teff),int(dr4))
