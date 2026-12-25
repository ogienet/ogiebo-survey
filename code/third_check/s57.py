import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from lc import *
from astropy.io import fits
f='/home/claude/skeptic2/cut/384880905_s0057.fits'; h=fits.open(f); d=h[1].data; t=np.array(d['TIME'],float); F=np.array(d['FLUX'],np.float32); q=np.array(d['QUALITY']); print(h[1].header.get('1CRV5P'),h[1].header.get('2CRV5P'),len(t),np.nanmin(t),np.nanmax(t))
ok=np.isfinite(t)&np.isfinite(F).all((1,2)); t,F,q=t[ok],F[ok],q[ok]; med=np.median(F[q==0],0); np.set_printoptions(linewidth=250,suppress=True,precision=0); print('median image S57'); print(np.round(med))
g=fits.open('/home/claude/skeptic2/cut/384880905_s0084.fits'); G=np.array(g[1].data['FLUX'],np.float32); print('median image S84 (same camera/ccd)'); print(np.round(np.nanmedian(G,0)))
u,c=np.unique(q,return_counts=True); print(dict(zip(u.tolist(),c.tolist())))
for a in np.array_split(np.arange(len(t)),8): print(round(t[a[0]],2),round(t[a[-1]],2),'centre',np.round(np.median(F[a][:,5:8,5:8],0).ravel()),'corner',np.round(np.median(F[a][:,0,0])))
