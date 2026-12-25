# ZTF ground-based photometry (1 arcsec pixels) folded on the TESS ephemeris
import sys, concurrent.futures as cf; from vetlib import *
a=pd.read_csv('work/stageA_flag.csv').set_index('tic'); ids=[int(x) for x in sys.argv[1:]]
def one(t):
    r=a.loc[t]; return t,r,ztf(r.ra,r.dec)
def fold(z,r,verbose=True):
    out={}
    for b in ('zg','zr','zi'):
        q=z[(z.filtercode==b)&(z.catflags==0)] if 'catflags' in z else z[z.filtercode==b]
        if len(q)<40: continue
        X=[];F=[];E=[]
        for oid,k in q.groupby('oid'):
            if len(k)<25: continue
            m=k.mag.values; f=10**(-0.4*(m-np.median(m)))-1; X+=list(k.hjd.values-2457000); F+=list(f); E+=list(k.magerr.values)
        X=np.array(X);F=np.array(F)
        if len(F)<40: continue
        s=1.4826*np.median(np.abs(F-np.median(F))); g=np.abs(F)<5*s+0.05; X=X[g];F=F[g]
        x=ph(X,r.P,r.t0); i=np.abs(x)<0.36*r.dur; o=np.abs(x)>0.65*r.dur; sec=np.abs(ph(X,r.P,r.t0+r.P/2))<0.36*r.dur; ev=np.abs(ph(X,2*r.P,r.t0))<0.36*r.dur; od=np.abs(ph(X,2*r.P,r.t0+r.P))<0.36*r.dur
        so=np.std(F[o]); d=np.mean(F[o])-np.mean(F[i]) if i.sum()>2 else np.nan
        out[b]=dict(n=len(F),nin=int(i.sum()),dep=d,err=so/np.sqrt(max(1,i.sum())),sec=np.mean(F[o&~sec])-np.mean(F[sec]) if sec.sum()>2 else np.nan,esec=so/np.sqrt(max(1,sec.sum())),even=np.mean(F[o])-np.mean(F[ev]) if ev.sum()>2 else np.nan,odd=np.mean(F[o])-np.mean(F[od]) if od.sum()>2 else np.nan,sc=so)
    return out
if __name__=='__main__':
    with cf.ThreadPoolExecutor(6) as ex:
        for t,r,z in ex.map(one,ids):
            if z is None: print(t,'no ZTF'); continue
            o=fold(z,r); print(f"{t} T{r['T']:.1f} P={r.P:.5f} TESS {100*r.depth:.2f}%  "+'  '.join(f"{b}: n={v['n']} in={v['nin']} depth={100*v['dep']:.2f}+-{100*v['err']:.2f}% (even {100*v['even']:.2f} odd {100*v['odd']:.2f}) sec={100*v['sec']:.2f}+-{100*v['esec']:.2f} rms={100*v['sc']:.2f}%" for b,v in o.items()),flush=True)
