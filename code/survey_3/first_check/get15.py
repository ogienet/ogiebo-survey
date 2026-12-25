# 15x15 TESS cutouts of the 17 stars, every sector (short exposures averaged to 10 min), same as stageA2.slim
import sys, concurrent.futures as cf, zipfile, io, os, time, urllib.request, numpy as np, pandas as pd; from astropy.io import fits
from cutall import secs
def slim(tic,ra,dec,s):
    out=f'tpfb/{tic}_s{s:04d}.fits'
    if os.path.exists(out): return out
    for k in range(3):
        try:
            b=urllib.request.urlopen(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&y=15&x=15&units=px&sector={s}',timeout=250).read(); z=zipfile.ZipFile(io.BytesIO(b)); n=[x for x in z.namelist() if x.endswith('.fits')][0]
            h=fits.open(io.BytesIO(z.read(n))); d=h[1].data; t=np.array(d['TIME'],float); F=np.array(d['FLUX'],np.float32); q=np.array(d['QUALITY']); g=(q==0)&np.isfinite(t)&(np.nansum(F,axis=(1,2))!=0); t=t[g];F=F[g]
            if len(t)<150: return None
            cad=np.median(np.diff(t)); m=max(1,int(round(1/144/cad))) if cad<0.004 else 1
            if m>1: # average m consecutive frames
                k2=len(t)//m*m; T2=t[:k2].reshape(-1,m); F2=F[:k2].reshape(-1,m,F.shape[1],F.shape[2]); ok=(T2[:,-1]-T2[:,0])<cad*(m+0.5); t=T2.mean(1)[ok]; F=F2.mean(1)[ok]
            c=fits.BinTableHDU.from_columns([fits.Column('TIME','D',array=t),fits.Column('FLUX',f'{F.shape[1]*F.shape[2]}E',dim=f'({F.shape[2]},{F.shape[1]})',array=F),fits.Column('QUALITY','J',array=np.zeros(len(t),int))])
            fits.HDUList([fits.PrimaryHDU(),c,h[2].copy()]).writeto(out,overwrite=True); return out
        except Exception as e: err=repr(e); time.sleep(3)
    print(tic,s,err[:100],flush=True); return None

a=pd.read_csv('work/stageA_flag.csv')
with cf.ThreadPoolExecutor(6) as ex: L=list(ex.map(lambda r:(r,secs(r.ra,r.dec)),a.itertuples()))
J=[(int(r.tic),r.ra,r.dec,s) for r,ss in L for s in ss]; print(len(J),'star-sectors',flush=True); print({int(r.tic):ss for r,ss in L},flush=True); t0=time.time()
with cf.ThreadPoolExecutor(6) as ex:
    for i,o in enumerate(ex.map(lambda j:(j,slim(*j)),J)):
        if o[1] is None: print('none',o[0][0],o[0][3],flush=True)
        if i%20==0: print(i,round(time.time()-t0),'s',flush=True)
print('done',round(time.time()-t0),'s')
