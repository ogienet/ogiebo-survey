# independent TESS vetting: per-event linear regression per pixel, PRF centroid of the difference image
import sys, glob, os, json, re, warnings, time
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares, nnls
B='/home/claude/skeptic8/'
S=json.load(open(B+'out/sectors.json')); T=pd.read_csv(B+'targets_ref.csv'); G=pd.read_csv(B+'gaia/neighbours.csv')
PF={}
for f in glob.glob(B+'prf/*.fits'):
    m=re.search(r'prf-(\d)-(\d)-row(\d+)-col(\d+)',f); PF.setdefault((int(m[1]),int(m[2])),[]).append((int(m[3]),int(m[4]),f))
def getprf(cam,ccd,row,col):
    L=PF[(cam,ccd)]; rs=np.array(sorted({a[0] for a in L})); cs=np.array(sorted({a[1] for a in L})); D={(a[0],a[1]):a[2] for a in L}
    i=np.clip(np.searchsorted(rs,row)-1,0,len(rs)-2); j=np.clip(np.searchsorted(cs,col)-1,0,len(cs)-2)
    u=np.clip((row-rs[i])/(rs[i+1]-rs[i]),0,1); v=np.clip((col-cs[j])/(cs[j+1]-cs[j]),0,1)
    A=0
    for (a,b,w) in [(i,j,(1-u)*(1-v)),(i+1,j,u*(1-v)),(i,j+1,(1-u)*v),(i+1,j+1,u*v)]:
        A=A+w*fits.getdata(D[(rs[a],cs[b])]).astype(float)
    g=(np.arange(117)-58)/9.
    sp=RectBivariateSpline(g,g,A,kx=2,ky=2)
    def ev(dy,dx):
        r=sp.ev(np.clip(dy,-6.4,6.4),np.clip(dx,-6.4,6.4)); r[(np.abs(dx)>6.4)|(np.abs(dy)>6.4)]=0; return r
    return ev
def tpl(dt,T14,T23,exp):
    o=np.zeros_like(dt); k=np.linspace(-.5,.5,7)
    for a in k:
        x=np.abs(dt+a*exp); o+=np.clip((T14/2-x)/max((T14-T23)/2,1e-6),0,1)
    return o/len(k)
def regress(t,F,P,T0,ph,T14,T23,exp,W,cad):
    """per event amplitude images; returns list of (n, A[npix], var-factor, s[npix])"""
    out=[]; n0=int(np.ceil((t[0]-T0)/P-ph)); n1=int(np.floor((t[-1]-T0)/P-ph))
    for n in range(n0,n1+1):
        tc=T0+(n+ph)*P; a,b=np.searchsorted(t,[tc-W,tc+W]); 
        if b-a<8: continue
        x=t[a:b]-tc; I=np.abs(x)<T14/2; L=x<-T14/2; R=x>T14/2; ns=(W-T14/2)/cad
        if I.sum()<0.7*T14/cad or L.sum()<0.5*ns or R.sum()<0.5*ns or np.max(np.diff(x))>0.35*T14+cad: continue
        z=x/W; X=np.c_[np.ones_like(z),z,z*z,-tpl(x,T14,T23,exp)]
        Pn=np.linalg.pinv(X); C=Pn@F[a:b]; res=F[a:b]-X@C; dof=max(1,len(x)-4)
        s=np.sqrt((res**2).sum(0)/dof); out.append((n,C[3],(Pn[3]**2).sum(),s,C[0]))
    return out
def wm(d,e):
    d=np.asarray(d);e=np.asarray(e); w=1/e**2; m=(w*d).sum()/w.sum(); er=1/np.sqrt(w.sum())
    c=((d-m)**2*w).sum()/max(1,len(d)-1); return m,er*np.sqrt(max(1,c)),c
def run(tic,verbose=True,Tov=None):
    tg=T[T.tic==tic].iloc[0]; P,T0,D=tg.period_d,tg.epoch_btjd,tg.duration_h/24
    T14,T23=(D,0.6*D) if Tov is None else Tov
    nb=G[G.tic==tic].copy(); nb['rp']=nb.phot_rp_mean_mag.fillna(nb.phot_g_mean_mag-0.8); me=nb[nb.source_id==tg.gaia_dr4].iloc[0]
    nb['f']=10**(-0.4*(nb.rp-me.rp)); nb=nb.sort_values('sep'); cosd=np.cos(np.radians(tg.dec))
    W=max(2.6*T14,0.2); W=min(W,0.42*P)
    rows=[]; LC=[]; cand={int(s):[] for s in nb.source_id[(nb.sep<80)&(nb.f>0.004)]}; EV=[]
    for f in sorted(glob.glob(f'{B}cut/{tic}_s*.fits')):
        sec=int(f[-9:-5]); 
        inf=[x for x in S[str(tic)] if int(x['sector'])==sec][0]; cam,ccd=int(inf['camera']),int(inf['ccd'])
        if sec>1000: continue
        with fits.open(f,memmap=False) as h:
            d=h[1].data; t=np.array(d['TIME'],float); q=np.array(d['QUALITY']); F=np.array(d['FLUX'],np.float32); hd=h[1].header; w=WCS(h[2].header)
        try: c0,r0=hd['1CRV5P'],hd['2CRV5P']
        except KeyError: c0,r0=1000,1000
        ok=np.isfinite(t)&(q==0)&np.isfinite(F).all((1,2))&(np.abs(F).sum((1,2))>0)
        t,F=t[ok],F[ok].astype(float); 
        if len(t)<200: print(sec,'few cadences'); continue
        cad=np.median(np.diff(t)); exp=0.99*cad
        ny,nx=F.shape[1:]; yy,xx=np.mgrid[:ny,:nx]
        px,py=w.all_world2pix(nb.ra.values,nb.dec.values,0); ti=np.where(nb.source_id.values==tg.gaia_dr4)[0][0]
        x0,y0=px[ti],py[ti]; prf=getprf(cam,ccd,r0+y0,c0+x0)
        med=np.median(F,0); r=np.hypot(xx-x0,yy-y0)
        mod0=sum(fk*prf(yy-b,xx-a) for fk,a,b in zip(nb.f,px,py))
        rank=np.argsort(med.ravel()); sky=np.zeros(ny*nx,bool); sky[rank[:int(0.35*ny*nx)]]=True; sky=sky.reshape(ny,nx)&(r>2.5)
        X=np.c_[np.ones(sky.sum()),(xx[sky]-6)/6,(yy[sky]-6)/6]; Pn=np.linalg.pinv(X); Fs=F[:,sky]
        co=Fs@Pn.T; rs=Fs-co@X.T; sg=1.4826*np.median(np.abs(rs),1)[:,None]; wt=np.abs(rs)<4*sg; Fs2=np.where(wt,Fs,co@X.T); co=Fs2@Pn.T
        full=np.c_[np.ones(ny*nx),(xx.ravel()-6)/6,(yy.ravel()-6)/6]; F=F-(co@full.T).reshape(F.shape)
        bg=co[:,0]; mb=np.median(bg); sb=1.4826*np.median(np.abs(bg-mb)); good=np.abs(bg-mb)<12*sb+0.0
        ap=r<1.6; lc=F[:,ap].sum(1); ml=np.median(lc); dl=np.diff(lc,prepend=lc[0]); sl=1.4826*np.median(np.abs(dl))/1.414
        run_=pd.Series(lc).rolling(int(round(0.25/cad))|1,center=True,min_periods=3).median().values
        good&=(lc-run_)<5*sl; good&=(lc-run_)>-0.12*abs(ml)-5*sl
        if good.sum()<200: print('sector',sec,'left out: no usable images'); continue
        t,F,lc=t[good],F[good],lc[good]; img=np.median(F,0); Fp=F.reshape(len(t),-1)
        # direct image PRF fit
        reg=(r<4.2); near=[k for k in range(len(nb)) if k!=ti and nb.sep.values[k]<21]
        big=[k for k in range(len(nb)) if k==ti or (nb.f.values[k]>0.05 and nb.sep.values[k]<175 and k not in near)]
        oth=[k for k in range(len(nb)) if k not in big and k not in near]
        def build(dx,dy,m):
            cols=[prf(yy[m]-py[k]-dy,xx[m]-px[k]-dx)+(sum(nb.f.values[j]*prf(yy[m]-py[j]-dy,xx[m]-px[j]-dx) for j in near) if k==ti else 0) for k in big]
            if oth: cols.append(sum(nb.f.values[k]*prf(yy[m]-py[k]-dy,xx[m]-px[k]-dx) for k in oth))
            cols+= [np.ones(m.sum()),-np.ones(m.sum())]; return np.array(cols).T
        def rf(p):
            A=build(p[0],p[1],reg); s,_=nnls(A,img[reg]); return (A@s-img[reg])/np.sqrt(np.abs(img[reg])+50)
        o=least_squares(rf,[0,0],bounds=([-1.2,-1.2],[1.2,1.2]),diff_step=1e-2); dx,dy=o.x
        A=build(dx,dy,reg); s,_=nnls(A,img[reg]); ftar=s[big.index(ti)]; fitrms=np.std(A@s-img[reg])/max(img[reg].max(),1)
        Aap=build(dx,dy,ap); contam=(Aap[:,:-2]@s[:-2]).sum(); tarap=(prf(yy[ap]-py[ti]-dy,xx[ap]-px[ti]-dx)*s[big.index(ti)]).sum(); cf=tarap/contam if contam>0 else np.nan
        X0,Y0=x0+dx,y0+dy
        Mfix=np.c_[sum(nb.f.values[k]*prf(yy[reg]-py[k]-dy,xx[reg]-px[k]-dx) for k in range(len(nb))),np.ones(reg.sum())]; ffix=np.linalg.lstsq(Mfix,img[reg],rcond=None)[0][0]
        # events
        ev=regress(t,Fp,P,T0,0.0,T14,T23,exp,W,cad); apv=ap.ravel()
        if len(ev)<1: print(tic,sec,'no events'); continue
        def evd(evs):  # aperture depth per event as fraction of baseline
            return np.array([(e[0],e[1][apv].sum()/e[4][apv].sum()) for e in evs])
        # aperture-level regress for errors
        L=lc[:,None]; ea=regress(t,L,P,T0,0.0,T14,T23,exp,W,cad)
        n_=np.array([e[0] for e in ea]); dA=np.array([e[1][0]/e[4][0] for e in ea]); eA=np.array([np.sqrt(e[2])*e[3][0]/e[4][0] for e in ea])
        md,ed,ch=wm(dA,eA)
        phs=[p for p in np.arange(0.12,0.89,0.04) if abs(p-0.5)>D/P*0.8]
        nul=[]
        for p in phs:
            en=regress(t,L,P,T0,p,T14,T23,exp,W,cad)
            if len(en)>=max(1,len(ea)//2): nul.append(wm([e[1][0]/e[4][0] for e in en],[np.sqrt(e[2])*e[3][0]/e[4][0] for e in en])[0])
        nstd=np.std(nul) if len(nul)>4 else np.nan
        es=regress(t,L,P,T0,0.5,T14,T23,exp,W,cad); ds=np.array([e[1][0]/e[4][0] for e in es]); ess=np.array([np.sqrt(e[2])*e[3][0]/e[4][0] for e in es])
        sd,se,_=wm(ds,ess) if len(ds) else (np.nan,np.nan,0)
        for a,b,c in zip(n_,dA,eA): EV.append((tic,sec,'p',a,b,c,cf))
        for a,b,c in zip([e[0] for e in es],ds,ess): EV.append((tic,sec,'s',a,b,c,cf))
        # difference image
        wts=np.array([1/(e[2]*np.median(e[3][(r<2).ravel()])**2) for e in ev]); AA=np.array([e[1] for e in ev]); sp=np.median([e[3] for e in ev],0)
        vf=np.array([e[2] for e in ev])
        def dimg(idx):
            w_=wts[idx]; return (w_[:,None]*AA[idx]).sum(0)/w_.sum(), sp*np.sqrt((w_**2*vf[idx]).sum())/w_.sum()
        DI,DE=dimg(np.arange(len(ev))); m3=(r<3.0); Dm=DI.reshape(ny,nx)[m3]; De=DE.reshape(ny,nx)[m3]
        def fitpos(Dm,De,start=(0,0)):
            def rr(p): 
                M=np.c_[prf(yy[m3]-Y0-p[1],xx[m3]-X0-p[0]),np.ones(m3.sum())]/De[:,None]; c,*_=np.linalg.lstsq(M,Dm/De,rcond=None); return M@c-Dm/De
            best=None
            for st in [start]+([(1,0),(-1,0),(0,1),(0,-1)] if start==(0,0) else []):
                o=least_squares(rr,st,bounds=([-3,-3],[3,3]),diff_step=1e-2)
                if best is None or o.cost<best.cost: best=o
            return best
        o=fitpos(Dm,De); ox,oy=o.x; chi=2*o.cost
        try: cv=np.linalg.inv(o.jac.T@o.jac)*max(1,chi/(m3.sum()-4)); fe=np.sqrt(np.diag(cv))
        except Exception: fe=np.array([9,9])
        bs=[]
        if len(ev)>=5:
            rg=np.random.default_rng(0)
            for _ in range(30):
                a,_b=dimg(rg.integers(0,len(ev),len(ev))); bs.append(fitpos(a.reshape(ny,nx)[m3],De,(ox,oy)).x)
            be=1.4826*np.median(np.abs(np.array(bs)-np.median(bs,0)),0); fe=np.maximum(fe,be)
        J=w.wcs.cd if w.wcs.has_cd() else w.pixel_scale_matrix
        v=J@np.array([ox,oy])*3600; vw=J@np.array([ox+dx,oy+dy])*3600; ve=np.sqrt((J*3600)**2@fe**2)
        # fixed-position chi2 for each Gaia star
        def fixed(a,b):
            M=np.c_[prf(yy[m3]-b,xx[m3]-a),np.ones(m3.sum())]/De[:,None]; c,*_=np.linalg.lstsq(M,Dm/De,rcond=None); cc=np.linalg.inv(M.T@M); return ((M@c-Dm/De)**2).sum(),c[0],np.sqrt(cc[0,0])
        c0_,a0,ae=fixed(X0,Y0)
        for k in range(len(nb)):
            sid=int(nb.source_id.values[k])
            if sid in cand: cc=fixed(px[k]+dx,py[k]+dy); cand[sid].append((cc[0]-chi,cc[1],chi,ftar*nb.f.values[k]))
        odd=n_%2!=0; do=wm(dA[odd],eA[odd]) if odd.any() else (np.nan,np.nan,0); de=wm(dA[~odd],eA[~odd]) if (~odd).any() else (np.nan,np.nan,0)
        rows.append(dict(tic=tic,sec=sec,cad_s=cad*86400,nev=len(ea),dap=100*md,edap=100*ed,chi2r=ch,null=100*nstd,cf=cf,dcor=100*md/cf,dprf=100*a0/ftar,edprf=100*ae/ftar,dodd=100*do[0],eodd=100*do[1],deven=100*de[0],eeven=100*de[1],dsec=100*sd,esec=100*se,offE=v[0],offN=v[1],wE=vw[0],wN=vw[1],dfix=100*a0/ffix,eE=ve[0],eN=ve[1],chi=chi,npx=m3.sum(),wcs_dx=dx,wcs_dy=dy,ftar=ftar,fitrms=fitrms,snr=np.sqrt(((Dm/De)**2).sum())))
        LC.append(np.c_[t,lc/np.median(lc),np.full(len(t),sec),np.full(len(t),cf)])
        np.savez(f'{B}out/{tic}_s{sec}_img.npz',img=img,DI=DI.reshape(ny,nx),DE=DE.reshape(ny,nx),px=px+dx,py=py+dy,sid=nb.source_id.values,gm=nb.phot_g_mean_mag.values,X0=X0,Y0=Y0,ox=ox,oy=oy)
    R=pd.DataFrame(rows); R.to_csv(f'{B}out/{tic}_sectors.csv',index=False)
    pd.DataFrame(EV,columns=['tic','sec','k','n','d','e','cf']).to_csv(f'{B}out/{tic}_events.csv',index=False)
    np.save(f'{B}out/{tic}_lc.npy',np.vstack(LC)); json.dump({str(k):v for k,v in cand.items()},open(f'{B}out/{tic}_cand.json','w'),default=float)
    return R,cand
if __name__=='__main__':
    pd.set_option('display.width',250); pd.set_option('display.max_columns',50)
    for a in sys.argv[1:]:
        t0=time.time(); R,cand=run(int(a))
        print(f'\n=== TIC {a}  ({time.time()-t0:.0f}s)')
        print(R[['sec','cad_s','nev','dap','edap','null','cf','dcor','dprf','edprf','dodd','eodd','deven','eeven','dsec','esec','offE','eE','offN','eN','chi','npx','wcs_dx','wcs_dy','snr']].to_string(index=False,float_format=lambda x:f'{x:.2f}'),flush=True)
