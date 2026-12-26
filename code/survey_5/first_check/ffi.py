import numpy as np, glob, sys, warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from wotan import flatten
from vetlib import ph
def phot(fn,ra,dec,P,t0,dur,Tmag=None,win=1.0,verbose=True):
    h=fits.open(fn); d=h[1].data; F=np.array(d['FLUX'],float); t=np.array(d['TIME'],float); q=np.array(d['QUALITY'])
    w=WCS(h[2].header); x,y=w.all_world2pix(ra,dec,0); x=float(x);y=float(y)
    g=(q==0)&np.isfinite(t)&(np.nansum(F,axis=(1,2))!=0); F=F[g];t=t[g]; ny,nx=F.shape[1:]
    yy,xx=np.mgrid[:ny,:nx]; r=np.hypot(xx-x,yy-y); med=np.nanmedian(F,0)
    ann=(r>4.0)&(r<7.5); lim=np.percentile(med[ann],45); bg=ann&(med<=lim); B=np.nanmedian(F[:,bg],axis=1)
    best=None
    for rad in (0.75,1.05,1.5,1.9,2.3):
        ap=r<rad
        if ap.sum()<1: continue
        f=np.nansum(F[:,ap]-B[:,None],axis=1); m=np.nanmedian(f)
        if m<=0: continue
        intr=np.abs(ph(t,P,t0))<0.6*dur
        cad=np.median(np.diff(t)); gap=0.5
        # east copy: a first flatten() call stood here whose result was overwritten below without being used; removed, output unchanged
        # mask transits when fitting the trend: replace them by interpolation
        ff=f/m; k=~intr; ft=ff.copy(); ft[intr]=np.interp(t[intr],t[k],ff[k]); 
        import scipy.ndimage as nd
        fl,tr=flatten(t,ft,method='biweight',window_length=win,break_tolerance=gap,edge_cutoff=0.0,cval=5.0,return_trend=True); y_=ff/tr-1
        ok=np.isfinite(y_); o=ok&~intr; s=1.4826*np.nanmedian(np.abs(y_[o]-np.nanmedian(y_[o]))); 
        # noise per hour for choosing the aperture
        sc=s*np.sqrt(cad*24)
        if best is None or sc<best['sc']: best=dict(sc=sc,rad=rad,t=t[ok],y=y_[ok]-np.nanmedian(y_[o]),s=s,npix=int(ap.sum()),med=m,cad=cad,raw=f[ok],bk=B[ok],x=x,y0=y)
    k=(best['y']<4.5*best['s'])&(best['y']>-6*best['s']-0.06); 
    for z in ('t','y','raw','bk'): best[z]=best[z][k]
    # leave out dips that are covered by less than half, and dips under strong scattered light: the brightest tenth of the sky values during the dip above 2.5 times the sector's median sky
    if len(best['t']) and not __import__('os').environ.get('ALLDIPS'):
        cad0=np.median(np.diff(best['t'])); n=np.round((best['t']-t0)/P).astype(int); xx=ph(best['t'],P,t0); m=np.nanmedian(best['bk']); keep=np.ones(len(n),bool); drop=[]
        for i in np.unique(n):
            z=(n==i)&(np.abs(xx)<0.75*dur)
            if z.sum() and ((m>0 and np.nanpercentile(best['bk'][z],90)>2.5*m) or z.sum()<0.5*1.5*dur/cad0): keep&=~((n==i)&(np.abs(xx)<1.5*dur)); drop.append(int(i))
        best['dropped']=drop
        for z in ('t','y','raw','bk'): best[z]=best[z][keep]
    return best
