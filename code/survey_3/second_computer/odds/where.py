
"""Where on the sky does the dip come from? For every sector: image just before and after the dips minus image during the dips, compared with what TESS would show if one source at a given place got fainter. All sectors are added up on the sky."""
import os, sys, json, numpy as np, pandas as pd, concurrent.futures as cf
sys.path.insert(0,os.getcwd()); import phot; phot.C=os.environ['CS_WORKDIR']+'/.cache/fpp2/'; C2=phot.C
from phot import *
g=np.arange(-48,48.1,3.)
def sector(r,sec,dx,dy):
    z=np.load(f"{C2}cut/{int(r['tic'])}_{sec}.npz"); t,q,F=z['t'],z['q'],z['F']; w=WCS(fits.Header.fromstring(str(z['w']))); cam,ccd,c0,r0=int(z['cam']),int(z['ccd']),float(z['c0']),float(z['r0'])
    ok=np.isfinite(t)&(q==0)&np.isfinite(F).all((1,2))&(np.abs(F).sum((1,2))>0); t,F=t[ok],F[ok].astype(float); ny,nx=F.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; x0,y0=(float(v) for v in w.all_world2pix(r['ra'],r['dec'],0)); prf=getprf(cam,ccd,r0+y0,c0+x0); med=np.median(F,0); rr=np.hypot(xx-x0,yy-y0)
    rank=np.argsort(med.ravel()); sky=np.zeros(ny*nx,bool); sky[rank[:int(.35*ny*nx)]]=True; sky=sky.reshape(ny,nx)&(rr>2.5); X=np.c_[np.ones(sky.sum()),(xx[sky]-6)/6,(yy[sky]-6)/6]; Pn=np.linalg.pinv(X); co=F[:,sky]@Pn.T; F=F-(co@np.c_[np.ones(ny*nx),(xx.ravel()-6)/6,(yy.ravel()-6)/6].T).reshape(F.shape); bg=co[:,0]; mb=np.median(bg); sb=1.4826*np.median(np.abs(bg-mb)); k=np.abs(bg-mb)<12*sb; t,F=t[k],F[k]
    D=r['D']/24; P=r['P']; n=np.round((t-r['Tc'])/P); x=t-r['Tc']-n*P; cad=np.median(np.diff(t)); I=np.abs(x)<max(.36*D,.55*cad); L=(x<-.62*D)&(x>-1.7*D-cad); R=(x>.62*D)&(x<1.7*D+cad); S=0;W=0;ni=no=0; Q=[]
    for m in np.unique(n[I]):
        a,b,c=(j&(n==m) for j in (I,L,R))
        if a.sum()<1 or b.sum()<2 or c.sum()<2: continue
        d=.5*(F[b].mean(0)+F[c].mean(0))-F[a].mean(0); v=1/(1/a.sum()+.25/b.sum()+.25/c.sum()); S=S+v*d; W+=v; Q.append((d,v))
    if len(Q)<2: return None
    img=S/W; s=1.4826*np.median(np.abs(np.diff(F,axis=0)),0)/1.414; s=np.sqrt(s**2+np.median(s)**2*.25)/np.sqrt(W); use=(rr<5.2); H=np.zeros((len(g),len(g))); A=np.zeros_like(H)
    cd=np.cos(np.radians(r['dec'])); GX,GY=np.meshgrid(g,g); px,py=w.all_world2pix(r['ra']+GX.ravel()/3600/cd,r['dec']+GY.ravel()/3600,0); d=img[use]; iv=1/s[use]**2
    def chi(px,py):
        m=prf(yy[use]-py-dy,xx[use]-px-dx); den=(iv*m*m).sum()
        if den<=0: return (iv*d*d).sum(),0.
        a=max(0.,(iv*m*d).sum()/den); return (iv*(d-a*m)**2).sum(),a
    for i,(a,b) in enumerate(zip(px,py)): H.flat[i],A.flat[i]=chi(a,b)
    nb=NB[(NB.tic==r['tic'])&(NB.sep<60)]; qx,qy=w.all_world2pix(nb.ra.values,nb.dec.values,0); hn=np.array([chi(a,b)[0] for a,b in zip(qx,qy)]); sc=max(1.,H.min()/max(1,use.sum()-3)); h0,a0=chi(x0,y0); return H/sc,h0/sc,hn/sc,(iv*d*d).sum()/sc,sc,len(Q),a0,np.sqrt(1/((iv*prf(yy[use]-y0-dy,xx[use]-x0-dx)**2).sum()))*np.sqrt(sc)
def star(r):
    try:
        T=None; h0=0;zero=0; hn=None; ns=0; used=[]
        for l in LCI[int(r['tic'])]:
            if not .05<l['cf']<2.5: continue
            o=sector(r,l['sec'],l['dx'],l['dy'])
            if o is None: continue
            T=o[0] if T is None else T+o[0]; h0+=o[1]; hn=o[2] if hn is None else hn+o[2]; zero+=o[3]; ns+=1; used.append((l['sec'],round(o[6]/o[7],1)))
        if T is None: return dict(tic=int(r['tic']),err='no dips covered')
        i=np.unravel_index(T.argmin(),T.shape); by,bx=g[i[0]],g[i[1]]; m=min(T.min(),h0); L=np.exp(-.5*(T-T.min())); L/=L.sum(); GX,GY=np.meshgrid(g,g); mx,my=(L*GX).sum(),(L*GY).sum(); ex,ey=np.sqrt((L*(GX-mx)**2).sum()),np.sqrt((L*(GY-my)**2).sum())
        nb=NB[(NB.tic==r['tic'])&(NB.sep<60)].copy(); nb['h']=hn; nb=nb[nb.source_id!=int(r['gaia'])]; me=NB[(NB.tic==r['tic'])&(NB.source_id==int(r['gaia']))].iloc[0]; nb['f']=10**(-.4*(nb.rp.fillna(nb.g-.8)-me.rp)); dep=max(r['depth0'],.003); nb=nb[nb.f*.9>dep*.6]; q=nb.sort_values('h').head(1)
        return dict(tic=int(r['tic']),nsec=ns,signal=np.sqrt(max(0,zero-m)),east=mx,north=my,err_e=ex,err_n=ey,off=np.hypot(mx,my),from_star=np.sqrt(max(0,h0-T.min())),nb_sep=float(q.sep.iloc[0]) if len(q) else np.nan,nb_dchi2=float(q.h.iloc[0]-h0) if len(q) else np.nan,nb_dG=float(q.g.iloc[0]-me.g) if len(q) else np.nan,n_nb=len(nb),sectors=str(used))
    except Exception as e: return dict(tic=int(r['tic']),err=repr(e)[:200])
if __name__=='__main__':
    NB=pd.read_csv(C2+'neighbours.csv',dtype={'source_id':'int64'}); A=pd.read_csv(C2+'table.csv'); LC=pickle.load(open(C2+'lc.pkl','rb')) if 'pickle' in globals() else __import__('pickle').load(open(C2+'lc.pkl','rb')); LCI={int(t):[dict(sec=l['sec'],dx=l['dx'],dy=l['dy'],cf=l['cf']) for l in LC if l['tic']==t and 'err' not in l] for t in A.tic}; del LC
    want=[int(x) for x in sys.argv[1:]]; f=C2+'where.csv'; old=pd.read_csv(f) if os.path.exists(f) else pd.DataFrame(columns=['tic']); A=A[A.tic.isin(want)] if want else A[~A.tic.isin(old.tic)]
    with cf.ProcessPoolExecutor(5) as ex: O=list(ex.map(star,A.to_dict('records')))
    O=pd.DataFrame(O); O=pd.concat([old[~old.tic.isin(O.tic)],O],ignore_index=True) if len(old) else O; O.to_csv(f,index=False); pd.set_option('display.width',250); print(O.round(2).to_string(index=False))
