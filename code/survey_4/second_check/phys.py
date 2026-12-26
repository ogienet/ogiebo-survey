# ellipsoidal/beaming amplitude, per-sector timing, transit shape (planet vs grazing vs twin EB at 2P)
import json, numpy as np, pandas as pd, warnings, batman, sys, time, os
from scipy.interpolate import BSpline
from scipy.optimize import least_squares
warnings.filterwarnings('ignore')
sys.path.insert(0,'/home/claude/skeptic8/code')
B='/home/claude/skeptic8/'; T=pd.read_csv(B+'targets_ref.csv'); D=pd.read_csv(B+'gaia/neighbours.csv'); AP=pd.read_csv(B+'gaia/tab_ap_xp.csv').set_index('source_id')
from tess import tpl
def star(t):
    d=D[(D.tic==t.tic)&(D.source_id==t.gaia_dr4)].iloc[0]; a=AP.reindex([t.gaia_dr4]).iloc[0]
    dt=d.teff-5772; bc=6e-2+6.731e-5*dt-6.647e-8*dt**2+2.859e-11*dt**3-7.197e-15*dt**4
    Mb=d.phot_g_mean_mag+5*np.log10(d.parallax/100)-d.ag+bc; L=10**(-0.4*(Mb-4.74)); R=np.sqrt(L)*(5772/d.teff)**2
    # same with half the GSP-Phot extinction, to show the systematic
    return dict(teff=d.teff,R=R,Rg=a.radius_gspphot,Rf=a.radius_flame,M=a.mass_flame if np.isfinite(a.mass_flame) else a.mass_gspphot)
def harm(t,y,P,T0,dur,knot,mask=0.65):
    ph=((t-T0)/P)%1; ph[ph>0.5]-=1; k=(np.abs(ph)*P>mask*dur)
    t,y,ph=t[k],y[k],ph[k]
    n=max(4,int(round((t[-1]-t[0])/knot))+1); kn=np.linspace(t[0],t[-1],n); tk=np.r_[[kn[0]]*3,kn,[kn[-1]]*3]; S=BSpline.design_matrix(np.clip(t,t[0],t[-1]-1e-9),tk,3).toarray()
    X=np.c_[S,np.cos(2*np.pi*ph),np.sin(2*np.pi*ph),np.cos(4*np.pi*ph),np.sin(4*np.pi*ph)]
    sc=np.linalg.norm(X,axis=0)+1e-12; Xs=X/sc; ok=np.ones(len(t),bool)
    for _ in range(3):
        c,*_r=np.linalg.lstsq(Xs[ok],y[ok],rcond=1e-10); r=y-Xs@c; s=1.4826*np.median(np.abs(r[ok]-np.median(r[ok]))); ok=np.abs(r)<4*s
    C=np.linalg.pinv(Xs[ok].T@Xs[ok])*s**2; return (c/sc)[-4:],(np.sqrt(np.diag(C))/sc)[-4:]
def wmean(a,e):
    a=np.array(a);e=np.array(e); w=1/e**2; m=(w*a).sum(0)/w.sum(0); c=(w*(a-m)**2).sum(0)/max(1,len(a)-1); return m,np.sqrt(np.maximum(1,c)/w.sum(0))
def fold(t,y,P,T0,dur,W):
    X=[];Y=[];S=[];N=[]
    for n in range(int(np.floor((t[0]-T0)/P)),int(np.ceil((t[-1]-T0)/P))+1):
        dt=t-(T0+n*P); k=np.abs(dt)<W
        if k.sum()<8: continue
        x=dt[k]; o=np.abs(x)>0.62*dur
        if (x[o]<0).sum()<3 or (x[o]>0).sum()<3: continue
        p=np.polyfit(x[o],y[k][o],1 if o.sum()<10 else 2); r=y[k]/np.polyval(p,x); s=np.std(r[o]); X.append(x);Y.append(r);S.append(np.full(k.sum(),s)); N.append(np.full(k.sum(),n))
    return (np.concatenate(X),np.concatenate(Y),np.concatenate(S),np.concatenate(N)) if X else (np.array([]),)*4
def lcm(x,k,b,ar,P,exp,u):
    p=batman.TransitParams(); p.t0=0;p.per=P;p.rp=k;p.a=ar;p.inc=np.degrees(np.arccos(min(1,b/ar)));p.ecc=0;p.w=90;p.u=u;p.limb_dark='quadratic'
    m=batman.TransitModel(p,x,supersample_factor=7 if exp>0.01 else 3,exp_time=exp); return m.light_curve(p)
def main(sel):
    rows=[]
    for t in T[T.tic.isin(sel)].itertuples():
        P,T0,dur=t.period_d,t.epoch_btjd,t.duration_h/24; st=star(t); R=pd.read_csv(f'{B}out/{t.tic}_sectors.csv'); good=np.isfinite(R.dprf)&np.isfinite(R.edprf)&np.isfinite(R.dap)&(R.edap<1)&(R.wcs_dx.abs()<0.35)&(R.wcs_dy.abs()<0.35); R=R[good]
        L=np.load(f'{B}out/{t.tic}_lc.npy')
        H=[];HE=[];OC=[]; F={}
        fk=[0.86,0.89,0.92,0.95,1.06,1.09,1.12,1.15,1.18]; NH={f:[] for f in fk}; NE={f:[] for f in fk}
        for r in R.itertuples():
            l=L[L[:,2]==r.sec]; tt,y=l[:,0],l[:,1]; dil=r.dprf/r.dap
            g=np.where(np.diff(tt)>0.8)[0]; segs=np.split(np.arange(len(tt)),g+1)
            for s in segs:
                if len(s)<60 or tt[s][-1]-tt[s][0]<3.5*P: continue
                try:
                    h,he=harm(tt[s],y[s]/np.median(y[s]),P,T0,dur,1.0*P)
                    if np.all(np.isfinite(he)) and np.all(he>0): H.append(h*dil);HE.append(he*dil)
                    ph=((tt[s]-T0+P/2)%P)-P/2; kk=np.abs(ph)>0.65*dur
                    for f in fk:
                        h,he=harm(tt[s][kk],y[s][kk]/np.median(y[s]),P*f,T0+0.3*P,0.0,1.0*P*f); NH[f].append(h*dil);NE[f].append(he*dil)
                except Exception as ex: pass
            x,yy,ss,_n=fold(tt,y,P,T0,dur,max(2.4*dur,0.18)); exp=r.cad_s/86400
            if len(x):
                F.setdefault(int(round(r.cad_s/200)),[]).append((x,1-(1-yy)*dil,ss*dil))
                sh=np.linspace(-0.045,0.045,91); c2=[]
                for q in sh:
                    m=tpl(x-q,dur,0.6*dur,exp); a=(m*(1-yy)/ss**2).sum()/(m*m/ss**2).sum(); c2.append((((1-yy)-a*m)**2/ss**2).sum())
                c2=np.array(c2); i=int(np.clip(c2.argmin(),2,88)); cu=(c2[i-2]-2*c2[i]+c2[i+2])/4; q=sh[i]; de=np.sqrt(2/max(cu,1e-9))*(sh[1]-sh[0]); OC.append((r.sec,q*1440,min(de*1440,60)))
        if len(H): m,e=wmean(H,HE); nul=np.array([wmean(NH[f],NE[f])[0] for f in fk]); ns=np.sqrt((nul**2).mean(0))
        else: m=np.zeros(4); e=np.full(4,.1); ns=np.full(4,.1); print(t.tic,'no sector quiet enough for the tide test: no limit from it')
        M=st['M'] if np.isfinite(st['M']) else 0.9; Rs=st['Rf'] if np.isfinite(st['Rf']) else (st['Rg'] if np.isfinite(st['Rg']) else st['R'])
        ar=(74.6*M*P**2)**(1/3.)/Rs
        def ell(mc): return 1.365*mc/M*(1/ar)**3
        A2=-m[2]; s2=max(e[2],ns[2]); mlim=(max(A2,0)+3*s2)/1.365*M*ar**3*1047.6
        u=(0.40,0.20); data=[]
        for c,lst in F.items():
            x=np.concatenate([a[0] for a in lst]);y=np.concatenate([a[1] for a in lst]);s=np.concatenate([a[2] for a in lst]); ex=c*200/86400.
            bw=max(ex/2,4/1440.); bi=np.round(x/bw).astype(int); bx=[];by=[];be=[]
            for b in np.unique(bi):
                k=bi==b; md=np.median(y[k]); k2=np.abs(y[k]-md)<4*s[k]; w=1/s[k]**2
                if k2.sum()<2: continue
                bx.append(np.average(x[k][k2],weights=w[k2]));by.append(np.average(y[k][k2],weights=w[k2]));be.append(1/np.sqrt(w[k2].sum()))
            data.append((np.array(bx),np.array(by),np.array(be),ex))
        np.save(f'{B}out/{t.tic}_fold.npy',np.array([np.c_[a[0],a[1],a[2],np.full(len(a[0]),a[3])] for a in data],dtype=object),allow_pickle=True)
        def mk(kind):
            def f(p):
                k,b,la,t0=p[:4]; o=[]
                for (x,y,s,ex) in data:
                    if kind=='pl': mm=lcm(x-t0,k,b,ar*np.exp(la),P,ex,u)
                    else: mm=0.5+0.5*lcm(x-t0,0.999,b,2.0*ar*np.exp(la),2*P,ex,u)
                    w=1/s**2; n=(w*y*mm).sum()/(w*mm*mm).sum(); o.append((y-n*mm)/s)
                return np.r_[np.concatenate(o),la/0.08]
            return f
        best={}; _k=np.isfinite(R.dprf)&np.isfinite(R.edprf)&(R.edprf>0); dp=np.average(R.dprf[_k],weights=1/R.edprf[_k]**2)/100
        for kind,starts in [('pl',[(np.sqrt(dp),b,0,0) for b in (0.1,0.4,0.7,0.9)]),('graz',[(0.25,b,0,0) for b in (0.95,1.05)]),('tw',[(0.999,b,0,0) for b in (1.6,1.7,1.8,1.88)])]:
            for s0 in starts:
                lo,hi={'pl':([0.02,0,-0.5,-0.03],[0.6,1.4,0.5,0.03]),'graz':([0.05,0.0,-0.5,-0.03],[0.9,1.8,0.5,0.03]),'tw':([0.99,1.0,-0.5,-0.03],[1.01,1.98,0.5,0.03])}[kind]
                f=mk('tw' if kind=='tw' else 'pl')
                if kind=='graz':
                    f0=f; f=lambda p,f0=f0: np.r_[f0(p),max(0,(1-p[0])-p[1])*300]
                try: o=least_squares(f,s0,bounds=(lo,hi),diff_step=1e-3,x_scale=[0.02,0.1,0.05,0.002])
                except Exception as ex_: continue
                if kind not in best or o.cost<best[kind].cost: best[kind]=o
        nd=sum(len(a[0]) for a in data); b0=best['pl']; cr=2*b0.cost/max(1,nd-4); sc=max(1,cr)
        try: cov=np.linalg.inv(b0.jac.T@b0.jac)*sc; pe=np.sqrt(np.diag(cov))
        except Exception: pe=[9]*4
        k=b0.x[0]; Rp=k*Rs*9.731
        oc=np.array(OC); w=1/oc[:,2]**2; moc=(w*oc[:,1]).sum()/w.sum(); chioc=(w*(oc[:,1]-moc)**2).sum()/max(1,len(oc)-1)
        print(f"\nTIC {t.tic}: Teff={st['teff']:.0f} R*={st['R']:.2f}/{st['Rg']:.2f}/{st['Rf']:.2f} M={M:.2f} a/R*={ar:.2f}  | ellipsoidal semi-amp={1e6*A2:.0f}+-{1e6*e[2]:.0f} ppm (null {1e6*ns[2]:.0f}); sin2={1e6*m[3]:.0f}+-{1e6*e[3]:.0f}; cos1={1e6*m[0]:.0f}+-{1e6*e[0]:.0f}(null {1e6*ns[0]:.0f}); sin1={1e6*m[1]:.0f}+-{1e6*e[1]:.0f}(null {1e6*ns[1]:.0f}); expect 0.1Msun={1e6*ell(0.1):.0f} ppm; 3sig mass limit={mlim:.0f} MJ")
        print(f"    timing: mean O-C={moc:.1f}+-{1/np.sqrt(w.sum()):.1f} min, chi2r={chioc:.1f}, per sector:",' '.join(f'{int(a)}:{b:+.0f}({c:.0f})' for a,b,c in oc))
        print(f"    shape: k={k:.4f}+-{pe[0]:.4f} b={b0.x[1]:.2f}+-{pe[1]:.2f} ln(a)={b0.x[2]:+.2f} chi2={2*b0.cost:.0f}/{nd-4} | grazing dchi2={(2*best['graz'].cost-2*b0.cost)/sc:.1f} (k={best['graz'].x[0]:.2f},b={best['graz'].x[1]:.2f}) | twin EB at 2P dchi2={(2*best['tw'].cost-2*b0.cost)/sc:.1f} (b={best['tw'].x[1]:.2f}, ln a={best['tw'].x[2]:+.2f}) | Rp={Rp:.2f} RJ",flush=True)
        rows.append(dict(tic=t.tic,Rs=Rs,Rs_mine=st['R'],teff=st['teff'],M=M,ar=ar,ell=1e6*A2,eell=1e6*e[2],nell=1e6*ns[2],ell01=1e6*ell(0.1),mlim=mlim,cos1=1e6*m[0],ncos1=1e6*ns[0],sin1=1e6*m[1],nsin1=1e6*ns[1],k=k,ek=pe[0],b=b0.x[1],eb=pe[1],lna=b0.x[2],chi=2*b0.cost,nd=nd,dgr=(2*best['graz'].cost-2*b0.cost)/sc,dtw=(2*best['tw'].cost-2*b0.cost)/sc,Rp=Rp,oc=moc,chioc=chioc))
        f=B+'out/phys.csv'; new=pd.DataFrame(rows)
        if os.path.exists(f): old=pd.read_csv(f); new=pd.concat([old[~old.tic.isin(new.tic)],new])
        new.to_csv(f,index=False)
if __name__=='__main__': main([int(a) for a in sys.argv[1:]] or list(T.tic))
