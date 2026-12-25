# joint transit fit: TESS pixels (6 sectors) + ZTF g,r,i + Gaia G,BP,RP
import numpy as np, pandas as pd, batman, emcee, sys, pickle
from vetlib import ph, gaia_epoch; from stageC2 import getz, series
tic=int(sys.argv[1]); P0,T0=float(sys.argv[2]),float(sys.argv[3]); npz=sys.argv[4]; dr4=int(sys.argv[5]); LD=eval(sys.argv[6]); rho0,erho=float(sys.argv[7]),float(sys.argv[8])
CAD={}; Z=np.load(npz); t,y,w,sec=Z['t'],Z['y'],Z['w'],Z['sec']
data=[]
for s in np.unique(sec):
    k=sec==s; cad=np.median(np.diff(t[k])); x=ph(t[k],P0,T0); m=np.abs(x)<0.16; data.append(dict(name=f'S{int(s)}',band='T',grp='TESS',t=t[k][m],y=y[k][m],e=np.full(m.sum(),1/np.sqrt(w[k][0])),exp=cad,ss=max(3,int(round(cad*1440/3))|1)))
z=getz(tic)
for fid,b in ((1,'g'),(2,'r'),(3,'i')):
    q=series(z,fid) if z is not None else None
    if q is None: continue
    X,F,E=q; x=ph(X,P0,T0); m=np.abs(x)<0.16; sc=np.std(F[np.abs(x)>0.05]); data.append(dict(name='ZTF '+b,band=b,grp='ZTF '+b,t=X[m],y=F[m]-np.median(F[np.abs(x)>0.05]),e=np.sqrt(sc**2*0.5+E[m]**2*0.5),exp=30/86400,ss=1))
g=gaia_epoch(dr4)
for band,fc in (('G','g'),('BP','bp'),('RP','rp')):
    f=g[fc+'_flux'].values.astype(float); tt=(g.btjd.values if band=='G' else g[fc+'_obs_time'].values.astype(float)+2455197.5-2457000.0-19.5/86400); k=np.isfinite(f)&np.isfinite(tt); f=f[k];tt=tt[k]; er=(g[fc+'_flux_error'].values.astype(float)[k])/np.median(f); f=f/np.median(f)-1; x=ph(tt,P0,T0); o=np.abs(x)>0.06; s=1.4826*np.median(np.abs(f[o]-np.median(f[o]))); f-=np.median(f[o]); m=(np.abs(f)<0.08); data.append(dict(name='Gaia '+band,band=band,grp='Gaia '+band,t=tt[m],y=f[m],e=np.maximum(er[m],s),exp=45/86400,ss=1))
grps=[]; 
for d in data:
    if d['grp'] not in grps: grps.append(d['grp'])
print('groups',grps,[ (d['name'],len(d['t'])) for d in data])
pm=batman.TransitParams(); pm.ecc=0; pm.w=90; pm.limb_dark='quadratic'
def aRs(P,rho): return (rho*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3)
def model(d,P,T0_,b,rho,k):
    a=aRs(P,rho); pm.t0=0; pm.per=P; pm.rp=abs(k); pm.a=a; pm.inc=np.degrees(np.arccos(min(b/a,0.9999))); pm.u=LD[d['band']]
    x=ph(d['t'],P,T0_); m=batman.TransitModel(pm,x,supersample_factor=d['ss'],exp_time=d['exp'],max_err=1.0,nthreads=1); f=m.light_curve(pm)-1
    return f
nG=len(grps)
def lnp(p):
    dP,dT,b,lr=p[:4]; ks=p[4:4+nG]
    if not (0<=b<1.3) or not(-1.5<lr<1.6) or np.any(ks<0) or np.any(ks>0.4) or b>1+ks.max(): return -np.inf
    l=-0.5*((np.exp(lr)-rho0)/erho)**2 if erho>0 else 0
    for d in data:
        f=model(d,P0+dP*1e-5,T0+dT*1e-3,b,np.exp(lr),ks[grps.index(d['grp'])]); r=d['y']-f; v=(r*r/d['e']**2); s2=np.maximum(1,1); l+=-0.5*np.sum(np.minimum(v,25)) if d['grp']!='TESS' else -0.5*np.sum(v)
    return l if np.isfinite(l) else -np.inf
if __name__=='__main__':
    from scipy.optimize import minimize
    best=None
    for b0 in (0.2,0.5,0.75,0.88):
        p0=np.r_[0,0,b0,np.log(rho0),np.full(nG,0.15)]; r=minimize(lambda p:-lnp(p) if np.isfinite(lnp(p)) else 1e10,p0,method='Nelder-Mead',options=dict(maxiter=2500,maxfev=2500,xatol=1e-4,fatol=0.05,adaptive=True)); print(b0,round(r.fun,1),np.round(r.x,3),flush=True)
        if best is None or r.fun<best.fun: best=r
    nd=len(best.x); nw=2*nd+6; rng=np.random.default_rng(1); st=best.x+rng.normal(size=(nw,nd))*np.r_[0.02,0.1,0.02,0.02,np.full(nG,0.002)]; st[:,2]=np.abs(st[:,2])
    S=emcee.EnsembleSampler(nw,nd,lnp); S.run_mcmc(st,1100,progress=False); c=S.get_chain(discard=450,flat=True); pickle.dump(dict(chain=c,grps=grps,best=best.x,P0=P0,T0=T0,data=data,LD=LD,lnp=S.get_log_prob(discard=450,flat=True)),open(f'work/fit_{tic}.pkl','wb'))
    q=lambda v:'%.5f +%.5f -%.5f'%(np.median(v),np.percentile(v,84)-np.median(v),np.median(v)-np.percentile(v,16))
    print('P',P0+np.median(c[:,0])*1e-5,'+-',np.std(c[:,0])*1e-5,' T0',T0+np.median(c[:,1])*1e-3,'+-',np.std(c[:,1])*1e-3); print('b',q(c[:,2])); print('rho*',q(np.exp(c[:,3]))); print('a/R*',q(np.array([aRs(P0,np.exp(v)) for v in c[:,3]])))
    for i,gp in enumerate(grps): print('Rp/R*',gp,q(c[:,4+i]))
