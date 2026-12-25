# belt fields: confirm every first-pass survivor with TESS image cutouts from all later sectors (binned to 10 min), one joint ephemeris
import sys, concurrent.futures as cf, zipfile, threading; from vetlib import *; import ffi; from astropy.table import Table
from cutall import secs
os.makedirs('tpfb',exist_ok=True); fn='work/stageA2.csv'
a=pd.read_csv('work/stageA_flag1.csv').drop_duplicates('gaia'); a=a[a.okA]; old=pd.read_csv(fn) if os.path.exists(fn) else pd.DataFrame(); done=set(old.gaia) if len(old) else set(); a=a[~a.gaia.isin(done)].sort_values('snr1',ascending=False,kind='stable')   # east copy: strongest first-pass signals first
if len(sys.argv)>1: a=a.head(int(sys.argv[1]))
print(len(a),'stars to confirm',flush=True)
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
S={}
def one(r):
    ss=secs(r.ra,r.dec); return r,[(s,slim(int(r.tic),r.ra,r.dec,s)) for s in ss]
def test(r,fl):
    D={}
    for s,f in fl:
        if f is None: continue
        try: b=ffi.phot(f,r.ra,r.dec,r.P,r.t0,max(r.dur,0.05)) if s==int(r.src[1:5]) else ffi.phot(f,r.ra,r.dec,r.P,r.t0,1e-6)   # other sectors: phase not known yet, no masking
        except Exception as e: continue
        if b is None or len(b['t'])<150 or b['s']>0.12: continue
        D[s]=b
    if not D: return None
    cat=lambda D,k:np.concatenate([D[s][k] for s in D])
    t=cat(D,'t');y=cat(D,'y');w=np.concatenate([np.full(len(D[s]['t']),1/D[s]['s']**2) for s in D]); sec=np.concatenate([np.full(len(D[s]['t']),s) for s in D])
    e=ephem(t,y,w,r.P,r.dur,dP=0.0045*max(1,r.P/1.5) if r.nsec<2 else 0.0008*max(1,r.P),over=6)
    # second pass: transits masked while detrending, now that the phase is known everywhere
    for s,f in fl:
        if s in D:
            try:
                b=ffi.phot(f,r.ra,r.dec,e['P'],e['t0'],max(e['dur'],0.05))
                if b is not None: D[s]=b
            except Exception: pass
    t=cat(D,'t');y=cat(D,'y');w=np.concatenate([np.full(len(D[s]['t']),1/D[s]['s']**2) for s in D]); sec=np.concatenate([np.full(len(D[s]['t']),s) for s in D]); e=ephem(t,y,w,e['P'],e['dur'],dP=0.00025*max(1,r.P),over=8); P,t0,du=e['P'],e['t0'],e['dur']
    o=dict(tic=int(r.tic),gaia=int(r.gaia),known=int(r.known),ra=r.ra,dec=r.dec,T=r['T'],G=r.G,bprp=r.bprp,src=r.src,P1=r.P,snr1=r.snr); o.update(e); d,ed,n=box(t,y,w,P,t0,du); o['depth']=d;o['edepth']=ed
    us=sorted(D); ds=[box(t[sec==k],y[sec==k],w[sec==k],P,t0,du) for k in us]; o['persec']=' '.join(f'{k}:{x[0]*1e3:.1f}+-{x[1]*1e3:.1f}' for k,x in zip(us,ds)); o['nsec']=len(us); o['nsec_ok']=sum(1 for x in ds if x[1]>0 and x[0]/x[1]>4); o['nsec_bad']=sum(1 for x in ds if np.isfinite(x[0]) and x[0]<0.45*d-2.5*x[1])
    q1=box(t,y,w,2*P,t0,du);q2=box(t,y,w,2*P,t0+P,du); o['odd'],o['even']=q1[0],q2[0]; o['oe_sig']=abs(q1[0]-q2[0])/np.hypot(q1[1],q2[1]); z=box(t,y,w,P,t0+P/2,du); o['sec05'],o['esec']=z[0],z[1]
    x=ph(t,P,t0); q=np.abs(x)>0.6*du; f=2*np.pi*x[q]/P; A=np.vstack([np.ones(q.sum()),np.cos(f),np.sin(f),np.cos(2*f),np.sin(2*f)]).T; sw=np.sqrt(w[q]); co,_,_,_=np.linalg.lstsq(A*sw[:,None],y[q]*sw,rcond=None); C=np.linalg.inv((A*w[q][:,None]).T@A); o['c1'],o['s1'],o['c2'],o['s2']=co[1:]; o['ec2']=np.sqrt(C[3,3])
    i=np.abs(x)<du/6; oo=(np.abs(x)>du*0.75)&(np.abs(x)<du*2.5); o['dmid']=np.average(y[oo],weights=w[oo])-(np.average(y[i],weights=w[i]) if i.sum()>1 else np.nan); o['d_aper']=o['d_psf']=np.nan; o['tglc_depth']=r.depth
    return o
R=[]; lock=threading.Lock()
with cf.ThreadPoolExecutor(6) as ex:
    for fu in cf.as_completed([ex.submit(one,r) for _,r in a.iterrows()]):
        try: r,fl=fu.result(); o=test(r,fl)
        except Exception as e: print('ERR',repr(e)[:120],flush=True); continue
        if o is None: continue
        R.append(o); pd.concat([old,pd.DataFrame(R)],ignore_index=True).to_csv(fn,index=False)
        print(f"{o['tic']} k{o['known']} T{o['T']:.1f} c{o['bprp']:.2f} P={o['P']:.6f} ({o['P1']:.4f}) snr {o['snr1']:.0f}->{o['snr']:.0f} dep {100*o['depth']:.2f}% (first {100*o['tglc_depth']:.2f}) dur {24*o['dur']:.2f}h ok {o['nsec_ok']}/{o['nsec']} bad {o['nsec_bad']} oe {o['oe_sig']:.1f} sec {1e3*o['sec05']:.1f}+-{1e3*o['esec']:.1f} | {o['persec']}",flush=True)
print('done',len(R))
