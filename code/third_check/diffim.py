# difference image per sector from my own per-pixel event regression; then (1) free position (2) joint amplitudes of target + neighbours
import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from lc import *; import extract as X
from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares
import json
def bgsub(F,gq,scene0,r,x0,y0):
    ny,nx=F.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; med=np.median(F[gq],0); D=F-med; cand=np.argsort(scene0.ravel()); sky=np.zeros(ny*nx,bool); sky[cand[:int(.45*ny*nx)]]=True; sky=sky.reshape(ny,nx)&(r>3.2)
    A=np.c_[np.ones(sky.sum()),(xx[sky]-x0)/6,(yy[sky]-y0)/6]; Y=D[:,sky]; Pn=np.linalg.pinv(A); co=Y@Pn.T
    for _ in range(3): res=Y-co@A.T; s=1.4826*np.median(np.abs(res),1,keepdims=True)+1e-9; co=np.where(np.abs(res)<3.5*s,Y,co@A.T)@Pn.T
    full=np.c_[np.ones(ny*nx),((xx-x0)/6).ravel(),((yy-y0)/6).ravel()]; return F-(co@full.T).reshape(F.shape)
def go(tic,verbose=True):
    P,T0,D=EP[tic]; Dd=D/24; k,b,ar=SH[tic]; S=np.load(f'{O}{tic}_ap.npy',allow_pickle=True); ra,dec,sid=X.TG[tic]; rows=[]; allA=[]
    for s in S:
        sec=s['sec']; 
        if tic==384880905 and sec==57: continue
        nb=s['nbf']; inf=[x for x in X.SEC[str(tic)] if int(x['sector'])==sec][0]; cam,ccd=int(inf['camera']),int(inf['ccd'])
        with fits.open(f"{X.S2}cut/{tic}_s{sec:04d}.fits",memmap=False) as h:
            d=h[1].data; t=np.array(d['TIME'],float); F=np.array(d['FLUX'],np.float32); hd=h[1].header; w=WCS(h[2].header)
        ok=np.isfinite(t)&np.isfinite(F).all((1,2))&(F.sum((1,2))!=0); t,F=t[ok],F[ok].astype(float); gq=s['gq']&(np.abs(s['bk'])<15*1.4826*np.median(np.abs(s['bk'][s['gq']]))); 
        ny,nx=F.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; prf=X.prf_at(cam,ccd,hd['2CRV5P']+s['y0'],hd['1CRV5P']+s['x0']); px,py=nb.px.values,nb.py.values; ti=int(np.where(nb.source_id==sid)[0][0]); X0,Y0=px[ti],py[ti]
        scene0=sum(f*prf(yy-b_,xx-a_) for f,a_,b_ in zip(nb.f,px,py)); r=np.hypot(xx-X0,yy-Y0); Fc=bgsub(F,s['gq'],scene0,r,s['x0'],s['y0'])[gq]; tt=t[gq]; cad=s['cad']; Z=Fc.reshape(len(tt),-1); W=max(1.6*Dd,0.17); A=[];V=[]
        ds=np.median(np.abs(np.diff(Z,axis=0)),0)*1.4826/np.sqrt(2)
        for n in range(int(np.floor((tt[0]-T0)/P)),int(np.ceil((tt[-1]-T0)/P))+1):
            tc=T0+n*P; a,c=np.searchsorted(tt,[tc-W,tc+W]); x=tt[a:c]-tc; I=np.abs(x)<.46*Dd; Lf=(x<-.5*Dd).sum();Rt=(x>.5*Dd).sum()
            if I.sum()<.75*.92*Dd/cad or Lf<.5*(W-.5*Dd)/cad or Rt<.5*(W-.5*Dd)/cad: continue
            m=model(x,P,k,b,ar,cad*.99); m=m/model(np.array([0.]),P,k,b,ar,1e-5)[0]; Q=np.c_[np.ones(len(x)),x/W,(x/W)**2,-m]; Pn=np.linalg.pinv(Q); C=Pn@Z[a:c]; A.append(C[3]); V.append((Pn[3]**2).sum())
        A=np.array(A); V=np.array(V); DI=(A/V[:,None]).sum(0)/(1/V).sum(); sc=np.std((A-DI)/np.sqrt(V)[:,None],axis=0,ddof=1) if len(A)>4 else ds; DE=np.maximum(sc,ds)/np.sqrt((1/V).sum()); ft=s['ftcat']; allA.append((sec,A,V,DE,prf,px,py,ti,ft,nb,w))
        m3=(r<3.6).ravel(); y,e=DI[m3],DE[m3]; YY,XX=yy.ravel()[m3],xx.ravel()[m3]
        def f1(p,full=False):
            M=np.c_[prf(YY-Y0-p[1],XX-X0-p[0]),np.ones(m3.sum())]/e[:,None]; c,*_=np.linalg.lstsq(M,y/e,rcond=None); return (c,((M@c-y/e)**2).sum()) if full else M@c-y/e
        o=least_squares(f1,[0,0],diff_step=1e-2); cv=np.linalg.inv(o.jac.T@o.jac)*max(1,2*o.cost/(m3.sum()-4)); J=(w.wcs.cd if w.wcs.has_cd() else w.pixel_scale_matrix)*3600; off=J@o.x; eo=np.sqrt(J**2@np.diag(cv))
        c0,chi0=f1([0,0],True); near=[j for j in range(len(nb)) if j!=ti and nb.sep.values[j]<75 and nb.f.values[j]>0.01]
        M=[prf(YY-Y0,XX-X0)*ft/100]+[prf(YY-py[j],XX-px[j])*ft/100 for j in near]; M=np.array(M+[np.ones(m3.sum())]).T/e[:,None]; cc,*_=np.linalg.lstsq(M,y/e,rcond=None); cvv=np.linalg.pinv(M.T@M); chiJ=((M@cc-y/e)**2).sum()
        rows.append(dict(tic=tic,sec=sec,nev=len(A),dep=100*c0[0]/ft,offE=off[0],eE=eo[0],offN=off[1],eN=eo[1],chi_free=2*o.cost,chi_fix=chi0,chi_joint=chiJ,npx=int(m3.sum()),dep_joint=cc[0],edep_joint=np.sqrt(cvv[0,0]),const=c0[1],near=[(int(nb.source_id.values[j]),round(float(nb.sep.values[j]),1),round(float(nb.f.values[j]),3),round(float(cc[1+i]),3),round(float(np.sqrt(cvv[1+i,1+i])),3)) for i,j in enumerate(near)]))
    return pd.DataFrame(rows),allA
if __name__=='__main__':
    sel=[int(a) for a in sys.argv[1:]] or list(EP); R=[]
    for tic in sel:
        d,_=go(tic); R.append(d); ex=wm(d.offE,np.hypot(d.eE,0.3)); ny_=wm(d.offN,np.hypot(d.eN,0.3)); print(f"\nTIC {tic}: mean offset E {ex[0]:+.2f}+-{ex[1]:.2f}  N {ny_[0]:+.2f}+-{ny_[1]:.2f} arcsec"); print(d[['sec','nev','dep','dep_joint','edep_joint','offE','eE','offN','eN','chi_free','chi_fix','chi_joint','npx']].round(2).to_string(index=False))
        ids={}
        for q in d.near:
            for a in q: ids.setdefault(a[0],[a[1],a[2],[],[]]); ids[a[0]][2].append(a[3]); ids[a[0]][3].append(a[4])
        for i,v in sorted(ids.items(),key=lambda z:z[1][0]): z=wm(v[2],v[3]); print(f"    neighbour {i} sep {v[0]}\" f={v[1]}: own dimming in % of TARGET light {z[0]:+.3f}+-{z[1]:.3f} ({z[0]/z[1]:+.1f} sig), i.e. {z[0]/v[1]:+.1f}+-{z[1]/v[1]:.1f}% of its own light")
        sys.stdout.flush()
    pd.concat(R).to_csv(O+'diffim.csv',index=False)
