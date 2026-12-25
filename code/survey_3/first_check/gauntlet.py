# full test battery for one star after another; results appended to work/gauntlet.csv
import sys, glob, re, time, traceback, json; import numpy as np, pandas as pd, batman
from scipy.optimize import minimize
from ffi import phot; from vetlib import ph, box, ephem, gaia_epoch; from stageC2 import getz, series; import phasecurve
A=pd.read_csv('work/stageA_flag.csv').drop_duplicates('tic').set_index('tic'); F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic')
def LD(T): # rough quadratic limb darkening by temperature
    g=[(6000,dict(T=(.30,.26),g=(.55,.21),r=(.38,.27),i=(.30,.27),G=(.38,.26),BP=(.48,.23),RP=(.30,.27))),(5500,dict(T=(.35,.23),g=(.65,.14),r=(.45,.22),i=(.36,.24),G=(.45,.22),BP=(.56,.18),RP=(.35,.24))),(4900,dict(T=(.40,.20),g=(.74,.07),r=(.54,.17),i=(.42,.20),G=(.52,.18),BP=(.66,.11),RP=(.40,.21))),(4300,dict(T=(.45,.16),g=(.83,.0),r=(.64,.10),i=(.48,.17),G=(.60,.13),BP=(.74,.05),RP=(.45,.18))),(0,dict(T=(.30,.28),g=(.55,.25),r=(.50,.25),i=(.33,.28),G=(.40,.27),BP=(.52,.25),RP=(.30,.29)))]
    for t,v in g:
        if T>=t: return v
def flux(x,P,b,a,k,u,exp,ss):
    pm=batman.TransitParams(); pm.ecc=0;pm.w=90;pm.limb_dark='quadratic';pm.t0=0;pm.per=P;pm.rp=k;pm.a=a;pm.inc=np.degrees(np.arccos(min(b/a,0.99999)));pm.u=list(u)
    return batman.TransitModel(pm,np.asarray(x,float),supersample_factor=ss,exp_time=exp,max_err=1.0,nthreads=1).light_curve(pm)-1
def wls(m,y,w):
    A_=np.vstack([m,np.ones(len(m))]).T; C=np.linalg.inv((A_*w[:,None]).T@A_); c=C@((A_*w[:,None]).T@y); return c[0],np.sqrt(C[0,0])
def comb(L):
    L=[z for z in L if np.isfinite(z[0]) and np.isfinite(z[1]) and z[1]>0]
    if not L: return np.nan,np.nan
    w=np.array([1/z[1]**2 for z in L]); v=np.array([z[0] for z in L]); return (v*w).sum()/w.sum(),1/np.sqrt(w.sum())
def run(tic):
    r=A.loc[tic]; f=F.loc[tic]; o=dict(tic=tic,ra=r.ra,dec=r.dec,Tmag=r['T']); D=[]; S={}
    for fn in sorted(glob.glob(f'tpf/{tic}_s*.fits')):
        s=int(re.search(r'_s(\d+)',fn).group(1))
        try: b=phot(fn,r.ra,r.dec,r.P,r.t0,r.dur)
        except Exception: continue
        if b is None or len(b['t'])<200 or b['s']>0.12: continue
        S[s]=b
    if not S: return None
    t=np.concatenate([S[s]['t'] for s in S]); y=np.concatenate([S[s]['y'] for s in S]); w=np.concatenate([np.full(len(S[s]['t']),1/S[s]['s']**2) for s in S]); sec=np.concatenate([np.full(len(S[s]['t']),s) for s in S])
    e=ephem(t,y,w,r.P,r.dur,dP=0.0005*max(1,r.P),over=8); P,t0,dur=e['P'],e['t0'],e['dur']; o.update(snr=e['snr'],nsec=len(S))
    o['persec']=' '.join('%d:%.2f+-%.2f'%((s,)+tuple(100*v for v in box(t[sec==s],y[sec==s],w[sec==s],P,t0,dur)[:2])) for s in S)
    teff=f.teff if np.isfinite(f.teff) else 5000.0; U=LD(teff); win=min(0.32*P,max(1.7*dur,0.09))
    for s in S:
        b=S[s]; tt,yy=b['t'],b['y']; cad=b['cad']; n=max(1,int(round(1/144/cad))) if cad<0.004 else 1
        if n>1:
            k=len(tt)//n*n; T2=tt[:k].reshape(-1,n); Y2=yy[:k].reshape(-1,n); g=(T2[:,-1]-T2[:,0])<cad*(n+0.5); tt=T2.mean(1)[g]; yy=Y2.mean(1)[g]
        sg=1.4826*np.median(np.abs(yy-np.median(yy))); D.append((tt,yy,np.full(len(tt),1/sg**2),cad*n,5 if cad*n<0.01 else 11,s))
    rho_g=f.mfl/f.rfl**3*1.41 if np.isfinite(f.mfl) and np.isfinite(f.rfl) else np.nan
    def m2(p):
        dP,dT,b,la,k=p; a=np.exp(la)
        if not(0<=b<1.7 and 0.01<k<0.7 and 1.2<a<60) or b>1+k or b>=a: return 1e12
        c=0
        for tt,yy,ww,ex,ss,s in D:
            x=ph(tt,P+dP*1e-5,t0+dT*1e-3); q=np.abs(x)<win; c+=np.sum(ww[q]*(yy[q]-flux(x[q],P,b,a,k,U['T'],ex,ss))**2)
        return c
    a0=np.log(max(2.2,(rho_g if np.isfinite(rho_g) else 1.8)*(P*86400)**2*6.674e-8/(3*np.pi))/1.0)/3 if False else np.log(((rho_g if np.isfinite(rho_g) else 1.8)*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3)); k0=np.sqrt(max(r.depth,0.002))
    best=None; fits=[]
    for b0,k1 in ((0.15,k0*0.93),(0.7,k0*1.02),(1.0,min(0.4,k0*1.8))):
        z=minimize(m2,[0,0,b0,a0,k1],method='Nelder-Mead',options=dict(maxiter=700,xatol=2e-4,fatol=0.05,adaptive=True)); fits.append(z)
        if best is None or z.fun<best.fun: best=z
    dP,dT,b,la,k=best.x; Pr,tr=P,t0; a=np.exp(la); o.update(P=Pr+dP*1e-5,t0=tr+dT*1e-3,b=b,aR=a,k=k,rho=3*np.pi*a**3/(6.674e-8*(P*86400)**2),rho_gaia=rho_g,chi2=best.fun)
    # best fit forced to be a real planet crossing a star of the Gaia density
    if np.isfinite(rho_g):
        z=min((minimize(lambda q:m2([q[0],q[1],q[2],np.log((np.clip(np.exp(q[4]),.6,1.6)*rho_g*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3)),q[3]])+ (q[4]/0.18)**2 + (0 if q[3]<0.25 else 1e6*(q[3]-.25)),[0,0,b0,k0,0],method='Nelder-Mead',options=dict(maxiter=500,xatol=2e-4,fatol=0.05,adaptive=True)) for b0 in (0.2,0.75)),key=lambda z:z.fun); o.update(dchi2_planet=z.fun-best.fun,b_p=z.x[2],k_p=z.x[3])
    if o.get('dchi2_planet',99)<6 and np.isfinite(rho_g): # shapes are equally good: use the physical planet solution as the template
        q=z.x; P+=q[0]*1e-5; t0+=q[1]*1e-3; b,k=q[2],q[3]; a=(np.clip(np.exp(q[4]),.6,1.6)*rho_g*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3); o['template']='planet'; o['P'],o['t0']=P,t0
    else: o['template']='free'; P=Pr+dP*1e-5; t0=tr+dT*1e-3
    d0=-flux(np.array([0.0]),P,b,a,k,U['T'],1e-4,1)[0]; o['depth0']=d0
    def sc(tt,yy,ww,ex,ss,u,sel=None,off=0):
        x=ph(tt,P,t0+off); q=np.abs(x)<win
        if sel is not None: q&=sel
        if q.sum()<8: return np.nan,np.nan
        m=flux(x[q],P,b,a,k,u,ex,ss)
        if (m<-0.2*d0).sum()<2: return np.nan,np.nan
        return wls(m,yy[q],ww[q])
    odd=[];ev=[];se=[]
    for tt,yy,ww,ex,ss,s in D:
        n=np.round((tt-t0)/P).astype(int); odd.append(sc(tt,yy,ww,ex,ss,U['T'],n%2==1)); ev.append(sc(tt,yy,ww,ex,ss,U['T'],n%2==0)); se.append(sc(tt,yy,ww,ex,ss,U['T'],None,P/2))
    (o['odd'],o['eodd']),(o['even'],o['eeven']),(o['sec'],o['esec'])=comb(odd),comb(ev),comb(se)
    try: zt=getz(tic)
    except Exception: zt=None
    for fid,bn in ((1,'g'),(2,'r'),(3,'i')):
        q=series(zt,fid) if zt is not None else None
        if q is None: continue
        X,Y,E=q; x=ph(X,P,t0); oo=np.abs(x)>0.6*dur; s=np.std(Y[oo]); 
        try: o['z'+bn],o['ez'+bn]=sc(X,Y,np.full(len(X),1/s**2),30/86400,1,U[bn])
        except Exception: pass
    g=gaia_epoch(f.dr4)
    if g is not None:
        for bn,u in (('g','G'),('bp','BP'),('rp','RP')):
            Y=g[bn+'_flux'].values.astype(float); X=g.btjd.values if bn=='g' else g[bn+'_obs_time'].values.astype(float)+2455197.5-2457000-19.5/86400; q=np.isfinite(Y)&np.isfinite(X); Y=Y[q];X=X[q]; er=g[bn+'_flux_error'].values.astype(float)[q]/np.median(Y); Y=Y/np.median(Y)-1; x=ph(X,P,t0); oo=np.abs(x)>0.6*dur; s=1.4826*np.median(np.abs(Y[oo]-np.median(Y[oo]))); Y-=np.median(Y[oo])
            def one(sh):
                m0=flux(ph(X,P,t0+sh),P,b,a,k,U[u],45/86400,1); q=np.isfinite(er)&(np.abs(Y)<0.25); q&=~((Y>4*s)|(Y<1.8*m0-4*s)&(m0<0)|(Y<-4*s)&(m0>-1e-9)); m=m0[q]; W=1/np.maximum(er[q],s)**2; den=(W*m*m).sum()
                if den<=0: return 1e9,np.nan,np.nan,0
                A1=(W*m*Y[q]).sum()/den; return (W*(Y[q]-A1*m)**2).sum()+(sh/0.0015)**2,A1,1/np.sqrt(den),int((m<-0.3*d0).sum())
            if bn=='g': shs=np.linspace(-0.004,0.004,17); gsh=min(shs,key=lambda v:one(v)[0])
            c2_,A1,eA,nn=one(gsh); o['G'+bn]=A1; o['eG'+bn]=eA; o['G'+bn+'_n']=nn
            o['s'+bn]=s
            if bn=='g': o['g_outdips']=int((-Y[oo]>max(0.5*d0,4.5*s)).sum())
    try:
        pc=phasecurve.run(tic,r.ra,r.dec,P,t0,max(dur,0.05),sorted(S),verbose=False)
        for n in ('cos1','sin1','cos2','sin2','sec'): o['pc_'+n],o['epc_'+n]=pc[n]
        al=1.38; M=f.mfl if np.isfinite(f.mfl) else 0.8; ar=(rho_g*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3) if np.isfinite(rho_g) else a; amp=al*ar**-3; o['m_tide']=-pc['cos2'][0]/amp*M*1047.6; o['em_tide']=pc['cos2'][1]/amp*M*1047.6
    except Exception as ex: o['pcerr']=repr(ex)[:80]
    o['Rp']=k*f.rfl*9.731 if np.isfinite(f.rfl) else np.nan; o['Rp_p']=o.get('k_p',np.nan)*f.rfl*9.731
    for c in ('gclass','gm','bprp4','plx','ruwe','teff','logg','rfl','mfl','erv','nrv','dr4'): o[c]=f[c]
    return o
if __name__=='__main__':
    fn='work/gauntlet.csv'; ids=[int(x) for x in sys.argv[1:]] or [int(x) for x in F.index]; done=set(); R=[]
    import os
    if os.path.exists(fn): old=pd.read_csv(fn); R=old.to_dict('records'); done=set(old.tic)
    for t in ids:
        if t in done or not glob.glob(f'tpf/{t}_s*.fits'): continue
        T=time.time()
        try: o=run(t)
        except Exception as e: print(t,'ERR',repr(e)[:160],flush=True); traceback.print_exc(limit=2); continue
        if o is None: print(t,'no usable tess',flush=True); continue
        R.append(o); pd.DataFrame(R).to_csv(fn,index=False); f=lambda n:'%.2f+-%.2f'%(o.get(n,np.nan),o.get('e'+n,np.nan))
        print(f"{t} T{o['Tmag']:.1f} Teff{o['teff']:.0f} P={o['P']:.5f} snr{o['snr']:.0f} nsec{o['nsec']} b={o['b']:.2f} k={o['k']:.3f} Rp={o['Rp']:.2f}RJ rho={o['rho']:.2f}/{o['rho_gaia']:.2f} dchi2pl={o.get('dchi2_planet',np.nan):.1f}(k={o.get('k_p',np.nan):.3f}) | odd {f('odd')} even {f('even')} sec {f('sec')} | g {f('zg')} r {f('zr')} i {f('zi')} | G {f('Gg')} BP {f('Gbp')} RP {f('Grp')} n{o.get('Gg_n')} | tide {o.get('m_tide',np.nan):.0f}+-{o.get('em_tide',np.nan):.0f}MJ | {time.time()-T:.0f}s",flush=True)
