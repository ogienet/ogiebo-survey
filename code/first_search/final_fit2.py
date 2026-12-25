# homogeneous final fit: common planet/star geometry in all bands, free TESS dilution, Gaia stellar density prior
import sys, os, pickle, time; import numpy as np, pandas as pd, batman, emcee; from scipy.optimize import minimize
from vetlib import ph, gaia_epoch, box; from gaia import tapdf; from stageC2 import getz, series; from gauntlet import LD, flux
F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); G=pd.read_csv('work/gauntlet.csv').drop_duplicates('tic',keep='last').set_index('tic')
import glob,re; from ffi import phot
EP=pd.read_csv('work/ephem_all.csv').drop_duplicates('tic',keep='last').set_index('tic')
def load(tic):
    f=F.loc[tic]; g=G.loc[tic]; P,t0=float(EP.loc[tic].P),float(EP.loc[tic].Tc); dur=float(f.dur); U=LD(f.teff); D=[]
    for fn in sorted(glob.glob(f'tpf/{tic}_s*.fits')):
        s=int(re.search(r'_s(\d+)',fn).group(1))
        try: b=phot(fn,f.ra,f.dec,P,t0,max(dur,0.05))
        except Exception: continue
        if b is None or len(b['t'])<200 or b['s']>0.12: continue
        D.append(('T',b['t'],b['y'],np.full(len(b['t']),1/b['s']**2),b['cad']))
    z=getz(tic)
    for fid,bn in ((1,'g'),(2,'r'),(3,'i')):
        q=series(z,fid) if z is not None else None
        if q is None: continue
        X,Y,E=q; x=ph(X,P,t0); o=np.abs(x)>0.6*dur; s=np.std(Y[o]); D.append((bn,X,Y-np.mean(Y[o]),np.full(len(X),1/s**2),30/86400))
    e=gaia_epoch(int(f.dr4))
    if e is not None:
        for bn,u in (('g','G'),('bp','BP'),('rp','RP')):
            Y=e[bn+'_flux'].values.astype(float); X=e.btjd.values if bn=='g' else e[bn+'_obs_time'].values.astype(float)+2455197.5-2457000-19.5/86400; q=np.isfinite(Y)&np.isfinite(X); Y=Y[q];X=X[q]; er=e[bn+'_flux_error'].values.astype(float)[q]/np.median(Y); Y=Y/np.median(Y)-1; x=ph(X,P,t0); o=np.abs(x)>0.6*dur; s=1.4826*np.median(np.abs(Y[o]-np.median(Y[o]))); Y-=np.median(Y[o]); q=np.isfinite(er)&(np.abs(Y)<0.25)&(Y<5*s); D.append((u,X[q],Y[q],1/np.maximum(er[q],s)**2,45/86400))
    return P,t0,dur,U,D
def run(tic,verbose=True,nstep=900):
    P,t0,dur,U,D=load(tic); f=F.loc[tic]; win=min(0.32*P,max(1.7*dur,0.085)); rho_g=f.mfl/f.rfl**3*1.411
    # 1) refine ephemeris on everything with the gauntlet shape
    g=G.loc[tic]; a0=(rho_g*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3); k0=float(np.sqrt(max(f.depth,0.003)))*0.95
    def chi_raw(P1,T1,b,a,k,Dl):
        c=0
        for bn,X,Y,W,ex in D:
            x=ph(X,P1,T1); q=np.abs(x)<win; m=flux(x[q],P1,b,a,k,U[bn],ex,11 if ex>0.015 else (5 if ex>0.005 else (3 if ex>0.002 else 1)))*(Dl if bn=='T' else 1); r=(Y[q]-m)**2*W[q]; c+=np.minimum(r,25 if bn!='T' else 1e9).sum()
        return c
    def m1(p):
        dP,dT,b,k,Dl=p; dP=0; dT=0
        if not(0<=b<1.05 and .02<k<.4 and .05<Dl<1.6): return 1e12
        return chi_raw(P+dP*1e-5,t0+dT*1e-3,b,a0,k,Dl)+((Dl-1)/0.5)**2
    z=min((minimize(m1,[0,0,b0,k0,1.0],method='Nelder-Mead',options=dict(maxiter=420,xatol=5e-4,fatol=0.05,adaptive=True)) for b0 in (0.25,0.7)),key=lambda z:z.fun); P1=P+z.x[0]*1e-5; T1=t0+z.x[1]*1e-3
    e_=EP.loc[tic]; P1=float(e_.P); T1=float(e_.Tc)
    # 2) bin TESS in phase by exposure class, keep others unbinned
    B=[]
    for cls,lo,hi in (('30min',.015,.03),('10min',.005,.015),('200s',.001,.005)):
        xs=[];ys=[];ws=[]; ex=[]
        for bn,X,Y,W,e_ in D:
            if bn=='T' and lo<e_<hi: xs.append(ph(X,P1,T1));ys.append(Y);ws.append(W);ex.append(e_)
        if not xs: continue
        x=np.concatenate(xs);y=np.concatenate(ys);w=np.concatenate(ws); q=np.abs(x)<win; x,y,w=x[q],y[q],w[q]; bw=0.0025; i=np.floor((x+win)/bw).astype(int); n=i.max()+1; sw=np.bincount(i,w,n); k=sw>0; B.append(('T',(np.bincount(i,w*x,n)/np.maximum(sw,1e-30))[k],(np.bincount(i,w*y,n)/np.maximum(sw,1e-30))[k],sw[k],float(np.median(ex)),11 if lo>.01 else (5 if lo>.004 else 3)))
    for bn,X,Y,W,e_ in D:
        if bn!='T': x=ph(X,P1,T1); q=np.abs(x)<win; B.append((bn,x[q],Y[q],W[q],e_,1))
    def lnp(p):
        dt,b,lr,k,Dl=p
        if not(0<=b<1.3 and .02<k<.45 and .05<Dl<1.6 and -3<lr<3.5) or b>1+k: return -np.inf
        rho=np.exp(lr); a=(rho*(P1*86400)**2*6.674e-8/(3*np.pi))**(1/3)
        if a<=1.2 or b>=a: return -np.inf
        l=-0.5*((lr-np.log(rho_g))/0.30)**2-0.5*((Dl-1)/0.5)**2-0.5*(dt/0.002)**2
        for bn,x,Y,W,ex,ss in B:
            m=flux(x-dt,P1,b,a,k,U[bn],ex,ss)*(Dl if bn=='T' else 1); r=(Y-m)**2*W; l+=-0.5*np.minimum(r,25 if bn!='T' else 1e9).sum()
        return l if np.isfinite(l) else -np.inf
    rng=np.random.default_rng(2); st=np.array([[0,abs(z.x[2])+rng.normal(0,.05),np.log(rho_g)+rng.normal(0,.05),z.x[3]*(1+rng.normal(0,.02)),z.x[4]*(1+rng.normal(0,.03))] for _ in range(22)]); st[:,0]=rng.normal(0,3e-4,22); st[:,1]=np.clip(np.abs(st[:,1]),0,1.0)
    S=emcee.EnsembleSampler(22,5,lnp); S.run_mcmc(st,nstep,progress=False); c=S.get_chain(discard=nstep//3,flat=True); L=S.get_log_prob(discard=nstep//3,flat=True); best=c[L.argmax()]
    q=lambda v:(np.median(v),(np.percentile(v,84)-np.percentile(v,16))/2); o=dict(tic=tic,P=P1,T0=T1+np.median(c[:,0]))
    for n,v in (('b',c[:,1]),('rho',np.exp(c[:,2])),('k',c[:,3]),('dil',c[:,4])): o[n],o['e_'+n]=q(v)
    ar=(np.exp(c[:,2])*(P1*86400)**2*6.674e-8/(3*np.pi))**(1/3); o['aR'],o['e_aR']=q(ar)
    dt,b,lr,k,Dl=best; a=(np.exp(lr)*(P1*86400)**2*6.674e-8/(3*np.pi))**(1/3)
    # 3) amplitude of the common model in each band separately
    for bn in ('T','g','r','i','G','BP','RP'):
        X=[(x,Y,W,flux(x-dt,P1,b,a,k,U[bn],ex,ss)*(Dl if bn=='T' else 1)) for b_,x,Y,W,ex,ss in B if b_==bn]
        if not X: continue
        num=sum((W*m*Y)[np.abs((Y-m)*np.sqrt(W))<5].sum() if bn!='T' else (W*m*Y).sum() for x,Y,W,m in X); den=sum((W*m*m)[np.abs((Y-m)*np.sqrt(W))<5].sum() if bn!='T' else (W*m*m).sum() for x,Y,W,m in X)
        if den>0: o['A_'+bn]=num/den; o['eA_'+bn]=1/np.sqrt(den)
    o['T14h']=24*P1/np.pi*np.arcsin(np.clip(np.sqrt(max(0,(1+k)**2-b*b))/a,0,1)); pickle.dump(dict(o=o,B=B,best=best,U=U,P1=P1,T1=T1,win=win,chain=c[::10]),open(f'work/final_{tic}.pkl','wb'))
    ra=f.rfl; o['Rp']=o['k']*ra*9.731
    if verbose: print(f"{tic} P={P1:.7f} T0={o['T0']:.5f} b={o['b']:.2f}+-{o['e_b']:.2f} k={o['k']:.4f}+-{o['e_k']:.4f} rho={o['rho']:.2f}+-{o['e_rho']:.2f} (Gaia {rho_g:.2f}) a/R={o['aR']:.2f} dil={o['dil']:.2f}+-{o['e_dil']:.2f} T14={o['T14h']:.2f}h Rp={o['Rp']:.2f}RJ | "+' '.join(f"{n} {o['A_'+n]:.2f}+-{o['eA_'+n]:.2f}" for n in ('T','g','r','i','G','BP','RP') if 'A_'+n in o),flush=True)
    return o
if __name__=='__main__':
    fn=os.environ.get('OUTCSV','work/final.csv'); R=pd.read_csv(fn).to_dict('records') if os.path.exists(fn) else []
    for t in map(int,sys.argv[1:]):
        if any(r['tic']==t for r in R): continue
        T=time.time()
        try: o=run(t); R.append(o); pd.DataFrame(R).to_csv(fn,index=False); print('   %.0fs'%(time.time()-T),flush=True)
        except Exception as e: import traceback; traceback.print_exc(limit=3); print(t,'ERR',repr(e)[:150],flush=True)
