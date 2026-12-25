
import os, glob, json, re, warnings; warnings.filterwarnings('ignore')
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(v,'1')
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import nnls, least_squares
C=os.environ['CS_WORKDIR']+'/.cache/fpp/'
COL='n tic gaia ra dec T P Tc D M R eR Teff E zg ezg zr ezr zi ezi G eG Mc eMc k Rp twin hid'.split()
def stars():
    T=pd.DataFrame([l.split() for l in open(C+'stars.txt').read().split('\n')],columns=COL).replace('-',np.nan)
    for c in COL: T[c]=T[c].astype('int64' if c in('n','tic','gaia') else float)
    return T
PF={}
def getprf(cam,ccd,row,col):
    if not PF:
        for f in glob.glob(C+'prf/*.fits'):
            m=re.search(r'prf-(\d)-(\d)-row(\d+)-col(\d+)',f); PF.setdefault((int(m[1]),int(m[2])),{})[(int(m[3]),int(m[4]))]=f
    D=PF[(cam,ccd)]; rs=np.array(sorted({a[0] for a in D})); cs=np.array(sorted({a[1] for a in D}))
    i=np.clip(np.searchsorted(rs,row)-1,0,len(rs)-2); j=np.clip(np.searchsorted(cs,col)-1,0,len(cs)-2)
    u=np.clip((row-rs[i])/(rs[i+1]-rs[i]),0,1); v=np.clip((col-cs[j])/(cs[j+1]-cs[j]),0,1); A=0
    for a,b,w in [(i,j,(1-u)*(1-v)),(i+1,j,u*(1-v)),(i,j+1,(1-u)*v),(i+1,j+1,u*v)]: A=A+w*fits.getdata(D[(rs[a],cs[b])]).astype(float)
    g=(np.arange(117)-58)/9.; sp=RectBivariateSpline(g,g,A,kx=2,ky=2)
    def ev(dy,dx):
        r=sp.ev(np.clip(dy,-6.4,6.4),np.clip(dx,-6.4,6.4)); r[(np.abs(dx)>6.4)|(np.abs(dy)>6.4)]=0; return r
    return ev
def one(a):
    """aperture light curve of one star in one sector, and the share of the light in the aperture that is the star's own"""
    tic,gaia,sec=a
    try:
        z=np.load(f'{C}cut/{tic}_{sec}.npz'); t,q,F=z['t'],z['q'],z['F']; w=WCS(fits.Header.fromstring(str(z['w']))); cam,ccd,c0,r0=int(z['cam']),int(z['ccd']),float(z['c0']),float(z['r0'])
        nb=pd.read_csv(C+'neighbours.csv',dtype={'source_id':'int64'}); nb=nb[nb.tic==tic].copy(); nb['rp']=nb.rp.fillna(nb.g-0.8); me=nb[nb.source_id==gaia].iloc[0]; nb['f']=10**(-0.4*(nb.rp-me.rp)); nb=nb.sort_values('sep')
        ok=np.isfinite(t)&(q==0)&np.isfinite(F).all((1,2))&(np.abs(F).sum((1,2))>0); t,F=t[ok],F[ok].astype(float)
        if len(t)<200: return dict(tic=tic,sec=sec,err='few points')
        cad=np.median(np.diff(t)); ny,nx=F.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; px,py=w.all_world2pix(nb.ra.values,nb.dec.values,0); ti=np.where(nb.source_id.values==gaia)[0][0]
        x0,y0=px[ti],py[ti]; prf=getprf(cam,ccd,r0+y0,c0+x0); med=np.median(F,0); r=np.hypot(xx-x0,yy-y0)
        rank=np.argsort(med.ravel()); sky=np.zeros(ny*nx,bool); sky[rank[:int(.35*ny*nx)]]=True; sky=sky.reshape(ny,nx)&(r>2.5)
        X=np.c_[np.ones(sky.sum()),(xx[sky]-6)/6,(yy[sky]-6)/6]; Pn=np.linalg.pinv(X); Fs=F[:,sky]; co=Fs@Pn.T; rs=Fs-co@X.T; sg=1.4826*np.median(np.abs(rs),1)[:,None]; co=np.where(np.abs(rs)<4*sg,Fs,co@X.T)@Pn.T
        F=F-(co@np.c_[np.ones(ny*nx),(xx.ravel()-6)/6,(yy.ravel()-6)/6].T).reshape(F.shape); bg=co[:,0]; mb=np.median(bg); sb=1.4826*np.median(np.abs(bg-mb)); good=np.abs(bg-mb)<12*sb
        img=np.median(F[good],0); reg=r<4.2; f=nb.f.values; sep=nb.sep.values
        near=[k for k in range(len(nb)) if k!=ti and sep[k]<21]; big=[k for k in range(len(nb)) if k==ti or (f[k]>.05 and sep[k]<175 and k not in near)]; oth=[k for k in range(len(nb)) if k not in big and k not in near]
        def build(dx,dy,m):
            c=[prf(yy[m]-py[k]-dy,xx[m]-px[k]-dx)+(sum(f[j]*prf(yy[m]-py[j]-dy,xx[m]-px[j]-dx) for j in near) if k==ti else 0) for k in big]
            if oth: c.append(sum(f[k]*prf(yy[m]-py[k]-dy,xx[m]-px[k]-dx) for k in oth))
            return np.array(c+[np.ones(m.sum()),-np.ones(m.sum())]).T
        def rf(p): A=build(p[0],p[1],reg); s,_=nnls(A,img[reg]); return (A@s-img[reg])/np.sqrt(np.abs(img[reg])+50)
        o=least_squares(rf,[0,0],bounds=([-1.2,-1.2],[1.2,1.2]),diff_step=1e-2); dx,dy=o.x; A=build(dx,dy,reg); s,_=nnls(A,img[reg]); best=None
        for rad in (1.0,1.6):
            ap=r<rad
            if ap.sum()<2: continue
            Aa=build(dx,dy,ap); tot=(Aa[:,:-2]@s[:-2]).sum(); cf=(prf(yy[ap]-py[ti]-dy,xx[ap]-px[ti]-dx)*s[big.index(ti)]).sum()/tot if tot>0 else np.nan
            lc=F[:,ap].sum(1); m=np.median(lc[good]); cf_model=cf; cf=cf*tot/m if m>0 else np.nan; lc=lc/m; sig=1.4826*np.median(np.abs(np.diff(lc[good])))/1.414
            if m>0 and np.isfinite(cf) and cf>0.02 and (best is None or sig/cf<best['sig']): best=dict(tic=tic,sec=sec,cad=cad,cf=cf,cf_model=cf_model,rad=rad,sig=sig/cf,t=t[good],y=lc[good],dx=dx,dy=dy)
        return best or dict(tic=tic,sec=sec,err='no usable aperture')
    except Exception as e: return dict(tic=tic,sec=sec,err=repr(e)[:150])
def cleaned(L):
    """drop spikes against a 0.25-day running median, keep dips up to 12%"""
    t,y=L['t'],L['y']; w=int(round(.25/L['cad']))|1; m=pd.Series(y).rolling(w,center=True,min_periods=3).median().values; s=L['sig']*L['cf']; g=((y-m)<5*s)&((y-m)>-(.12*L['cf']+5*s)); return t[g],y[g]
def fold(L,P,T0,D,W):
    """every dip on its own straight base line; returns time from mid-dip, relative flux on the star, error, orbit number"""
    t,y=cleaned(L); X=[];Y=[];S=[];N=[]
    for n in range(int(np.floor((t[0]-T0)/P)),int(np.ceil((t[-1]-T0)/P))+1):
        a,b=np.searchsorted(t,[T0+n*P-W,T0+n*P+W]); x=t[a:b]-T0-n*P; v=y[a:b]; o=np.abs(x)>.60*D; ns=(W-.6*D)/L['cad']
        if (x[o]<0).sum()<max(2,.4*ns) or (x[o]>0).sum()<max(2,.4*ns): continue
        p=np.polyfit(x[o],v[o],1); r=(v/np.polyval(p,x)-1)/L['cf']; X.append(x);Y.append(r);N.append(np.full(len(x),n)); S.append(r[o])
    if not X: return None
    s=1.4826*np.median(np.abs(np.concatenate(S))); X,Y,N=map(np.concatenate,(X,Y,N)); return X,Y,np.full(len(X),max(s,1e-5)),N
