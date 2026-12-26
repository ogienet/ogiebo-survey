# final radius fit, corrected: TESS depths carry the measured share of the star's own light in every sector (PRF photometry of the second check) instead of a free scale factor
# usage: final_fit3.py first|belt|east TIC...
import sys, os; which=sys.argv[1]; ids=[int(x) for x in sys.argv[2:]]; base={'first':'/home/claude','belt':'/home/claude/belt','east':'/home/claude/east','n17':'/home/claude/np2'}[which]; SK={'first':'/home/claude/skeptic','belt':'/home/claude/skeptic2','east':'/home/claude/skeptic2','n17':'/home/claude/skeptic8'}[which]
os.chdir(base); sys.path.insert(0,SK+'/code'); sys.path.insert(0,base); sys.argv=['x']
import pickle, numpy as np, pandas as pd, emcee; from scipy.optimize import minimize
from vetlib import ph, gaia_epoch; from stageC2 import getz, series; from gauntlet import LD, flux
import importlib; phys=importlib.import_module('phys'); refine=importlib.import_module('refine')
F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); G=pd.read_csv('work/gauntlet.csv').drop_duplicates('tic',keep='last').set_index('tic'); TR=pd.read_csv(SK+'/targets_ref.csv').drop_duplicates('tic',keep='last').set_index('tic')
def ephemeris(tic,R,L):
    t=TR.loc[tic]; P,T0,dur=t.period_d,t.epoch_btjd,t.duration_h/24
    if (which=='first' or os.environ.get('MYEPH')) and os.path.exists('work/ephem_all.csv'):
        e=pd.read_csv('work/ephem_all.csv').drop_duplicates('tic',keep='last').set_index('tic')
        if tic in e.index: e=e.loc[tic]; return float(e.P),float(e.eP),float(e.Tc),float(e.eTc),int(e.n),float(e.chi2)
    for _ in range(3):
        o=refine.oc(tic,P,T0,dur,R,L); w=1/o[:,3]**2; n0=int(round((o[:,1]*w).sum()/w.sum()))
        if len(o)>1: c,cv=np.polyfit(o[:,1]-n0,o[:,2],1,w=1/o[:,3],cov='unscaled'); P+=c[0]; T0=T0+c[1]-c[0]*n0; eP,eT=np.sqrt(cv[0,0]),np.sqrt(cv[1,1])
        else: T0+=o[0,2]; eP=np.nan; eT=o[0,3]
    o=refine.oc(tic,P,T0,dur,R,L); ch=((o[:,2]/o[:,3])**2).sum(); f_=max(1,np.sqrt(ch/max(1,len(o)-2))); return P,eP*f_,T0+n0*P,eT*f_,len(o),ch
NW=int(os.environ.get('WALK','22'))
def run(tic,nstep=int(os.environ.get('NSTEP','1000'))):
    f=F.loc[tic]; U=LD(f.teff); rho_g=f.mfl/f.rfl**3*1.411; dur=float(TR.loc[tic].duration_h)/24
    R=pd.read_csv(f'{SK}/out/{tic}_sectors.csv'); R=R[np.isfinite(R.dprf)&np.isfinite(R.edprf)&np.isfinite(R.dap)&(R.edap<1)&(R.wcs_dx.abs()<0.35)&(R.wcs_dy.abs()<0.35)]; R=R[~R.sec.isin([int(x) for x in os.environ.get('DROP','').split(',') if x])]; L=np.load(f'{SK}/out/{tic}_lc.npy'); P,eP,Tc,eTc,nt,ch=ephemeris(tic,R,L)
    win=min(0.32*P,max(1.7*dur,0.085)); B=[]; cls={}
    for r in R.itertuples():
        l=L[L[:,2]==r.sec]; x,y,s,_n=phys.fold(l[:,0],l[:,1],P,Tc,dur,max(2.4*dur,0.18)); dil=r.dprf/r.dap
        if len(x): cls.setdefault(round(r.cad_s/200),[]).append((x,-(1-y)*dil,s*dil,r.cad_s/86400))
    for c,q in cls.items():
        x=np.concatenate([a[0] for a in q]);y=np.concatenate([a[1] for a in q]);s=np.concatenate([a[2] for a in q]); ex=np.median([a[3] for a in q]); k=(np.abs(x)<win)&(np.abs(y-np.median(y))<np.maximum(6*s,0.10)); x,y,w=x[k],y[k],1/s[k]**2; bw=0.0025; i=np.floor((x+win)/bw).astype(int); n=i.max()+1; sw=np.bincount(i,w,n); g=sw>0; B.append(('T',(np.bincount(i,w*x,n)[g]/sw[g]),(np.bincount(i,w*y,n)[g]/sw[g]),sw[g],ex,11 if ex>.015 else (5 if ex>.005 else 3)))
    z=getz(tic)
    for fid,bn in ((1,'g'),(2,'r'),(3,'i')):
        q=series(z,fid) if z is not None else None
        if q is None: continue
        X,Y,E=q; x=ph(X,P,Tc); o=np.abs(x)>0.6*dur; s=np.std(Y[o]); q=np.abs(x)<win; B.append((bn,x[q],Y[q]-np.mean(Y[o]),np.full(q.sum(),1/s**2),30/86400,1))
    e=gaia_epoch(int(f.dr4))
    if e is not None:
        for bn,u in (('g','G'),('bp','BP'),('rp','RP')):
            if bn=='g' and tic==24790287: continue   # a star 0.34 arcsec away disturbs Gaia's G windows (scatter 4.8%, against 0.7% expected)
            Y=e[bn+'_flux'].values.astype(float); X=e.btjd.values if bn=='g' else e[bn+'_obs_time'].values.astype(float)+2455197.5-2457000-19.5/86400; q=np.isfinite(Y)&np.isfinite(X); Y=Y[q];X=X[q]
            if len(Y)<8: continue
            er=e[bn+'_flux_error'].values.astype(float)[q]/np.median(Y); Y=Y/np.median(Y)-1; x=ph(X,P,Tc); o=np.abs(x)>0.6*dur; s=1.4826*np.median(np.abs(Y[o]-np.median(Y[o]))); Y-=np.median(Y[o]); q=np.isfinite(er)&(np.abs(Y)<0.25)&(np.abs(x)<win); B.append((u,x[q],Y[q],1/np.maximum(er[q],s)**2,45/86400,1))
    def lnp(p):
        dt,b,lr,k,Dl=p
        if not(0<=b<1.3 and .02<k<.45 and .5<Dl<1.6 and -3<lr<3.5) or b>1+k: return -np.inf
        rho=np.exp(lr); a=(rho*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3)
        if a<=1.2 or b>=a: return -np.inf
        l=-0.5*((lr-np.log(rho_g))/0.30)**2-0.5*((Dl-1)/float(os.environ.get('DLS','0.05')))**2-0.5*(dt/0.002)**2
        for bn,x,Y,W,ex,ss in B:
            m=flux(x-dt,P,b,a,k,U[bn],ex,ss)*(Dl if bn=='T' else 1); r=(Y-m)**2*W; l+=-0.5*np.minimum(r,25 if bn!='T' else 1e9).sum()
        return l if np.isfinite(l) else -np.inf
    k0=np.sqrt(np.average(R.dprf,weights=1/R.edprf**2)/100)*0.94; best0=None
    for b0 in (0.2,0.6,0.85):
        m=minimize(lambda p:-lnp(p) if np.isfinite(lnp(p)) else 1e9,[0,b0,np.log(rho_g),k0,1.0],method='Nelder-Mead',options=dict(maxiter=900,xatol=1e-4,fatol=0.02,adaptive=True)); best0=m if best0 is None or m.fun<best0.fun else best0
    rng=np.random.default_rng(2); st=np.array([[rng.normal(0,3e-4),abs(best0.x[1]+rng.normal(0,.05)),best0.x[2]+rng.normal(0,.05),best0.x[3]*(1+rng.normal(0,.015)),1+rng.normal(0,.02)] for _ in range(NW)])
    S=emcee.EnsembleSampler(NW,5,lnp,moves=[(emcee.moves.DEMove(),0.8),(emcee.moves.DESnookerMove(),0.2)] if NW>22 else None); S.run_mcmc(st,nstep,progress=False); c=S.get_chain(discard=nstep//3,flat=True); lg=S.get_log_prob(discard=nstep//3,flat=True); best=c[lg.argmax()]; q=lambda v:(np.median(v),(np.percentile(v,84)-np.percentile(v,16))/2)
    o=dict(tic=tic,P=P,eP=eP,T0=Tc,eT0=eTc,nt=nt,chi2t=ch)
    for n,v in (('b',c[:,1]),('rho',np.exp(c[:,2])),('k',c[:,3]),('dil',c[:,4])): o[n],o['e_'+n]=q(v)
    ar=(np.exp(c[:,2])*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3); o['aR'],o['e_aR']=q(ar); dt,b,lr,k,Dl=best; a=(np.exp(lr)*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3); chi=0;nd=0
    for bn in ('T','g','r','i','G','BP','RP'):
        X=[(x,Y,W,flux(x-dt,P,b,a,k,U[bn],ex,ss)*(Dl if bn=='T' else 1)) for b_,x,Y,W,ex,ss in B if b_==bn]
        if not X: continue
        g=[np.abs((Y-m)*np.sqrt(W))<(5 if bn!='T' else 1e9) for x,Y,W,m in X]; den=sum((W*m*m)[j].sum() for (x,Y,W,m),j in zip(X,g)); num=sum((W*m*Y)[j].sum() for (x,Y,W,m),j in zip(X,g))
        if den>0: o['A_'+bn]=num/den; o['eA_'+bn]=1/np.sqrt(den)
        if bn=='T': chi=sum((W*(Y-m)**2).sum() for x,Y,W,m in X); nd=sum(len(x) for x,Y,W,m in X)
    o['T14h']=24*P/np.pi*np.arcsin(np.clip(np.sqrt(max(0,(1+k)**2-b*b))/a,0,1)); o['chiT']=chi; o['nT']=nd; o['Rp']=o['k']*f.rfl*9.731; g=[b_ for b_ in ('g','r','i','G') if 'A_'+b_ in o and o['eA_'+b_]<2]; o['onstar']=np.sqrt(sum(max(0,o['A_'+b_]/o['eA_'+b_])**2 for b_ in g))
    tq=[];dq=[]
    for v in c[::max(1,len(c)//250)]:
        aa=(np.exp(v[2])*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3); tq.append(24*P/np.pi*np.arcsin(np.clip(np.sqrt(max(0,(1+v[3])**2-v[1]**2))/aa,0,1))); dq.append(-1e6*float(flux(np.array([0.0]),P,v[1],aa,v[3],U['T'],1e-4,1)[0]))
    o['T14'],o['e_T14']=q(np.array(tq)); o['depth'],o['e_depth']=q(np.array(dq)); o['nsec']=int(R.sec.nunique()) if which!='first' else nt
    pickle.dump(dict(o=o,B=B,best=best,U=U,P=P,T0=Tc,win=win,chain=c[::10]),open(f'work/final3w_{tic}.pkl','wb'))
    print(f"{tic} P={P:.7f}+-{eP:.7f} T0={Tc:.5f}+-{eTc:.5f} (n{nt} chi2 {ch:.1f}) b={o['b']:.2f}+-{o['e_b']:.2f} k={o['k']:.4f}+-{o['e_k']:.4f} rho={o['rho']:.2f} (Gaia {rho_g:.2f}) scale={o['dil']:.2f}+-{o['e_dil']:.2f} T14={o['T14h']:.2f}h Rp={o['Rp']:.2f} chi2T {chi:.0f}/{nd} on-star {o['onstar']:.1f} | "+' '.join(f"{x} {o['A_'+x]:.2f}+-{o['eA_'+x]:.2f}" for x in ('T','g','r','i','G','BP','RP') if 'A_'+x in o),flush=True); return o
fn=os.environ.get('FIN','work/final3.csv'); Rw=pd.read_csv(fn).to_dict('records') if os.path.exists(fn) else []
for t in ids:
    try: o=run(t)
    except Exception as e: import traceback; traceback.print_exc(); print(t,'ERR',repr(e)[:200],flush=True); continue
    Rw=[r for r in Rw if r['tic']!=t]+[o]; pd.DataFrame(Rw).to_csv(fn,index=False)
