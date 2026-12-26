# own detrending: masked Tukey-biweight running location (half-window ~0.55 d), per orbit chunk; own event table
import numpy as np, pandas as pd, sys, batman, warnings; warnings.filterwarnings('ignore')
from numba import njit
sys.path.insert(0,'/home/claude/skeptic9/code'); from cfg16 import O,O7,EP,SH,EP7,SH7,BASE,NAME
BGX=3.0   # blind quality rule: drop cadences where the excess background inside the aperture is more than BGX times the star's own light
BAD=set()  # (tic,sector) pairs rejected on image quality, filled from badsec.csv
import os
if os.path.exists(O+'badsec.csv'): BAD={(int(r.tic),int(r.sec)) for r in pd.read_csv(O+'badsec.csv').itertuples()}
@njit(cache=True)
def biw(t,y,use,hw,out):
    n=len(t); a=0; b=0
    for i in range(n):
        while t[a]<t[i]-hw: a+=1
        while b<n and t[b]<=t[i]+hw: b+=1
        z=y[a:b][use[a:b]]
        if len(z)<6: out[i]=np.nan; continue
        m=np.median(z); s=np.median(np.abs(z-m))
        for _ in range(4):
            if s<=0: break
            u=(z-m)/(6*s); w=np.where(np.abs(u)<1,(1-u*u)**2,0.0); m=np.sum(w*z)/np.sum(w)
        out[i]=m
def model(ph_d,P,k,b,ar,exp):
    p=batman.TransitParams(); p.t0=0;p.per=P;p.rp=k;p.a=ar;p.inc=np.degrees(np.arccos(b/ar));p.ecc=0;p.w=90;p.u=[0.4,0.2];p.limb_dark='quadratic'
    o=np.argsort(ph_d); m=batman.TransitModel(p,ph_d[o],supersample_factor=9 if exp>0.01 else 5 if exp>0.004 else 3,exp_time=exp); r=np.empty_like(ph_d); r[o]=1-m.light_curve(p); return r
def phase(t,P,T0): return ((t-T0+P/2)%P)-P/2
def load(tic,ri=1,hw=0.55,mask=0.62,P=None,T0=None,extra_mask=None,keepbad=False):
    """returns list per sector of dict t,y(detrended, normalised, dilution corrected dip),sig,cad"""
    P0,T00,D=(EP.get(tic) or EP7[tic]); P=P or P0; T0=T0 or T00; D=D/24; S=np.load(f'{O if tic in EP else O7}{tic}_ap.npy',allow_pickle=True); out=[]
    for s in S:
        if (tic,s['sec']) in BAD or (tic,s['sec'])==(384880905,57): continue
        L=s['L'][:,ri]; g=s['gq'].copy(); bk=s['bk']; sb=1.4826*np.median(np.abs(bk[g])); 
        dbk=np.abs(np.gradient(bk)); sd=1.4826*np.median(dbk[g]); g&=(np.abs(bk)<15*sb); g&=(np.abs(bk)*s['npx'][ri]<BGX*s['ftcat'])
        t=s['t'][g]; y=L[g]; cad=s['cad']/1.0; b=bk[g]
        ph=phase(t,P,T0); inn=np.abs(ph)<mask*D
        if extra_mask is not None: inn|=extra_mask(t)
        # spikes upward/downward out of transit
        out_=np.full(len(t),np.nan); 
        gap=np.where(np.diff(t)>0.35)[0]; seg=np.split(np.arange(len(t)),gap+1); keep=np.ones(len(t),bool)
        for k in seg:
            if len(k)<20: keep[k]=False; continue
            o=np.empty(len(k)); biw(t[k],y[k],~inn[k],hw,o); 
            bad=np.isnan(o)
            if bad.all(): keep[k]=False; continue
            if bad.any(): o[bad]=np.interp(t[k][bad],t[k][~bad],o[~bad])
            out_[k]=o
        z=y/out_-1; cf=s['cfC'][ri]; z=z/cf; so=1.4826*np.nanmedian(np.abs(z[(~inn)&keep]-np.nanmedian(z[(~inn)&keep])))
        keep&=np.isfinite(z)&((z<4.5*so)); keep&=~((~inn)&(z<-5*so))
        # drop first/last 0.25 d of each segment ramp? only flagged
        out.append(dict(sec=s['sec'],t=t[keep],y=z[keep],sig=so,cad=cad,inn=inn[keep],bk=b[keep],raw=y[keep],tr=out_[keep],cf=cf))
    return out
def events(tic,S,P,T0,D,sh,phoff=0.0,W=None):
    """per event amplitude of the template (1 = full model depth); depth in % ; sigma from sliding the same measurement through the masked light curve"""
    k,b,ar=sh; rows=[]; D=D/24; W=W or max(1.6*D,0.16)
    dep0=model(np.array([0.0]),P,k,b,ar,1e-5)[0]
    for s in S:
        t,y=s['t'],s['y']; cad=s['cad']; exp=cad*0.99; nexp=D/cad
        def meas(tc,excl):
            a,c=np.searchsorted(t,[tc-W,tc+W]); x=t[a:c]-tc; v=y[a:c]
            if excl is not None: q=~excl[a:c]; x=x[q]; v=v[q]
            I=np.abs(x)<0.5*D*0.92; Lf=(x<=-0.5*D).sum(); Rt=(x>=0.5*D).sum(); fI=I.sum()/max(1,(0.92*D/cad)); fL=Lf/((W-0.5*D)/cad); fR=Rt/((W-0.5*D)/cad)
            if I.sum()<2 or Lf+Rt<4: return (np.nan,np.nan,fI,fL,fR)
            m=model(x,P,k,b,ar,exp); X=np.c_[np.ones(len(x)),-m]; C,res,rk,_=np.linalg.lstsq(X,v,rcond=None); cv=np.linalg.inv(X.T@X); return (C[1],np.sqrt(cv[1,1])*s['sig'],fI,fL,fR)
        # null: slide over out-of-transit stretch
        ex=s['inn']; nul=[]; ne=[]
        if len(t)<50: continue  # a sector with no usable exposures
        for tc in np.arange(t[0]+W,t[-1]-W,max(D/2,cad)):
            if np.abs(phase(np.array([tc]),P,T0+phoff*P))[0]<0.62*D+0.5*D: continue
            r=meas(tc,ex)
            if np.isfinite(r[0]) and r[2]>0.8 and r[3]>0.5 and r[4]>0.5: nul.append(r[0]/r[1])
        nul=np.array(nul); infl=max(1.0,1.4826*np.median(np.abs(nul-np.median(nul)))) if len(nul)>15 else 1.3; tail=np.percentile(nul,[0.5,99.5]) if len(nul)>50 else (np.nan,np.nan)
        for n in range(int(np.floor((t[0]-T0-phoff*P)/P)),int(np.ceil((t[-1]-T0-phoff*P)/P))+1):
            tc=T0+(n+phoff)*P
            if tc<t[0]-W or tc>t[-1]+W: continue
            A,e,fI,fL,fR=meas(tc,None); rows.append(dict(tic=tic,sec=s['sec'],n=n,tc=tc,A=A*dep0*100,e=e*infl*dep0*100,fI=fI,fL=fL,fR=fR,infl=infl,cad=round(cad*86400)))
    return pd.DataFrame(rows),dep0
def wm(d,e):
    d=np.asarray(d,float); e=np.asarray(e,float); w=1/e**2; m=(w*d).sum()/w.sum(); c=((d-m)**2*w).sum(); return m,1/np.sqrt(w.sum()),c,len(d)-1
