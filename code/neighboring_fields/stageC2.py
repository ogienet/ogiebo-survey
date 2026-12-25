import sys, pickle, concurrent.futures as cf; from vetlib import *; import ztfs3
a=pd.read_csv('work/stageA_flag.csv').set_index('tic'); os.makedirs('work/ztf',exist_ok=True)
def getz(t):
    fn=f'work/ztf/{t}.pkl'
    if os.path.exists(fn): return pickle.load(open(fn,'rb'))
    r=a.loc[t]; d=ztfs3.lc(r.ra,r.dec,1.5); rows=[]
    if d is not None:
        for _,q in d.iterrows():
            L=q.lightcurve; n=len(L['hmjd']); rows.append(pd.DataFrame(dict(t=np.array(L['hmjd'],float)-56999.5+69.2/86400,mag=np.array(L['mag'],float),err=np.array(L['magerr'],float),flag=np.array(L.get('catflags',np.zeros(n)),float),fid=q.filterid,oid=q.objectid)))
    z=pd.concat(rows,ignore_index=True) if rows else None
    pickle.dump(z,open(fn,'wb')); return z
def series(z,fid):
    X=[];F=[];E=[]
    q=z[(z.fid==fid)&((z.flag.astype(int)&32768)==0)&np.isfinite(z.mag)]
    for o,k in q.groupby('oid'):
        if len(k)<20: continue
        f=10**(-0.4*(k.mag.values-np.median(k.mag.values)))-1; X.append(k.t.values);F.append(f);E.append(k.err.values)
    if not X: return None
    X=np.concatenate(X);F=np.concatenate(F);E=np.concatenate(E); s=1.4826*np.median(np.abs(F-np.median(F))); g=np.abs(F)<5*s+0.06
    return X[g],F[g],E[g]
def foldz(z,r,P=None,t0=None,dur=None):
    P=P or r.P; t0=t0 or r.t0; dur=dur or r.dur; out={}
    for fid,b in ((1,'g'),(2,'r'),(3,'i')):
        s=series(z,fid)
        if s is None: continue
        X,F,E=s; x=ph(X,P,t0); i=np.abs(x)<0.36*dur; o=np.abs(x)>0.65*dur; sc=np.std(F[o]); sec=np.abs(ph(X,P,t0+P/2))<0.36*dur; ev=np.abs(ph(X,2*P,t0))<0.36*dur; od=np.abs(ph(X,2*P,t0+P))<0.36*dur
        D=lambda k:(F[o].mean()-F[k].mean(), sc/np.sqrt(max(1,k.sum())))
        out[b]=dict(n=len(F),nin=int(i.sum()),dep=D(i),sec=D(sec),ev=D(ev),od=D(od),sc=sc)
    return out
if __name__=='__main__':
    ids=[int(x) for x in sys.argv[1:]]
    with cf.ThreadPoolExecutor(2) as ex:
        for t,z in zip(ids,ex.map(getz,ids)):
            r=a.loc[t]
            if z is None: print(t,'no ztf'); continue
            print(f"{t} T{r['T']:.1f} P={r.P:.5f} TESS {100*r.depth:.2f}% | "+' | '.join(f"{b} n={v['n']} in={v['nin']} {100*v['dep'][0]:.2f}+-{100*v['dep'][1]:.2f}% ev {100*v['ev'][0]:.2f} od {100*v['od'][0]:.2f} (+-{100*v['ev'][1]:.2f}) sec {100*v['sec'][0]:.2f}+-{100*v['sec'][1]:.2f}" for b,v in foldz(z,r).items()),flush=True)
