# out-of-transit phase curve from raw TESS pixels: tides, Doppler beaming, reflected/thermal light, secondary eclipse
import sys, glob; from ffi import *; from vetlib import box; from scipy.interpolate import BSpline
def run(tic,ra,dec,P,t0,dur,secs,knot=0.0,verbose=True,harm=True):
    knot=knot or max(1.6*P,1.5); X=[];Y=[];W=[];S=[];col=[];blocks=[]
    for s in secs:
        b=phot(f'tpf/{tic}_s{s:04d}.fits',ra,dec,P,t0,dur); t=b['t']; f=b['raw']/np.median(b['raw']); 
        # split at gaps
        g=np.where(np.diff(t)>0.6)[0]; ed=np.r_[0,g+1,len(t)]
        for a,z in zip(ed[:-1],ed[1:]):
            if z-a<100: continue
            tt=t[a:z]; ff=f[a:z]; L=tt[-1]-tt[0]; n=max(1,int(round(L/knot))); kn=np.r_[[tt[0]]*3,np.linspace(tt[0],tt[-1]+1e-6,n+1),[tt[-1]+1e-6]*3]; nb=len(kn)-4; B=np.array([BSpline(kn,np.eye(nb)[i],3)(tt) for i in range(nb)]).T
            blocks.append((tt,ff,B,s))
    # iterate: joint linear fit of all splines + harmonics
    nh=5; tot=sum(b[2].shape[1] for b in blocks); 
    AtA=np.zeros((tot+nh,tot+nh)); Atb=np.zeros(tot+nh); res=[]
    sig=[None]*len(blocks); msk=[None]*len(blocks); co=None
    for it in range(4):
        AtA[:]=0;Atb[:]=0;o=0
        for i,(tt,ff,B,s) in enumerate(blocks):
            x=ph(tt,P,t0); ph1=2*np.pi*x/P; tr=np.abs(x)<0.62*dur; se=np.abs(ph(tt,P,t0+P/2))<0.5*dur
            H=np.vstack([np.cos(ph1),np.sin(ph1),np.cos(2*ph1),np.sin(2*ph1),-se.astype(float)]).T; A=np.hstack([B,H]); nb=B.shape[1]
            if co is None: c0,_,_,_=np.linalg.lstsq(B[~tr],ff[~tr],rcond=None); r=ff-B@c0
            else: r=ff-B@co[o:o+nb]-H@co[tot:]
            sg=1.4826*np.median(np.abs(r[~tr]-np.median(r[~tr]))); m=~tr&(np.abs(r)<4*sg); 
            # red noise: scale errors by the scatter of 2h bins
            nbn=max(1,int(round(0.0833/np.median(np.diff(tt))))); rr=r[m]; k=len(rr)//nbn*nbn; be=rr[:k].reshape(-1,nbn).mean(1).std()*np.sqrt(nbn); se_=max(sg,be); w=1/se_**2
            sig[i]=(sg,be); msk[i]=m; idx=np.r_[np.arange(o,o+nb),np.arange(tot,tot+nh)]; Aw=A[m]; AtA[np.ix_(idx,idx)]+=w*Aw.T@Aw; Atb[idx]+=w*Aw.T@ff[m]; o+=nb
        co=np.linalg.solve(AtA+1e-9*np.eye(len(AtA)),Atb)
    C=np.linalg.inv(AtA+1e-9*np.eye(len(AtA))); a=co[tot:]; e=np.sqrt(np.diag(C)[tot:])
    out=dict(cos1=(a[0],e[0]),sin1=(a[1],e[1]),cos2=(a[2],e[2]),sin2=(a[3],e[3]),sec=(a[4],e[4]))
    if verbose: print(tic,'ppm:',{k:f'{v[0]*1e6:.0f}+-{v[1]*1e6:.0f}' for k,v in out.items()},'| noise inflation',round(np.median([b/s for s,b in sig]),2))
    return out
if __name__=='__main__':
    o=run(393946979,211.795078,43.871131,1.12014983,1739.38426,0.078,(16,23,49,50,76,77))
    for kn in (1.2,2.5,3.5): run(393946979,211.795078,43.871131,1.12014983,1739.38426,0.078,(16,23,49,50,76,77),knot=kn)
    # expected ellipsoidal amplitude per unit mass
    k,aR,M,u,g=0.145,4.94,0.93,0.55,0.45; al=0.15*(15+u)*(1+g)/(3-u); amp=al*(1/aR)**3; print('tide on star: cos2 = -%.0f ppm x (Mc/0.1Msun)'%(amp*0.1/M*1e6)); c,e=o['cos2']; print('mass from tides: %.0f +- %.0f MJ'%(-c/amp*M*1047.6,e/amp*M*1047.6))
