# east: find image cutouts that were cut short by a timeout, so they are fetched again instead of silently dropping a sector
import glob,os,sys; from astropy.io import fits
L=sorted(glob.glob('/home/claude/east/tpfb/*.fits'),key=os.path.getmtime); N=int(sys.argv[1]) if len(sys.argv)>1 else len(L); bad=[]
for f in L[-N:]:
    try:
        with fits.open(f,memmap=False) as h:
            assert len(h)==3; d=h[1].data; assert len(d['TIME'])>100 and d['FLUX'].shape[1:]==(15,15) or d['FLUX'].ndim==3; h[2].header['CRVAL1']; float(d['FLUX'][-1].sum())
    except Exception as e: bad.append((f,repr(e)[:80],os.path.getsize(f)))
print(len(L),'cutouts,',min(N,len(L)),'read,',len(bad),'broken'); [print(*b) for b in bad]
