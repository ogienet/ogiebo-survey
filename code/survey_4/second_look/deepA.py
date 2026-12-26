# Second look, stage A: gentler first cuts on the saved search lists, then every TGLC sector of each star together, with noise measured from the star itself
import sys,os,io,time,json,concurrent.futures as cf,urllib.request,urllib.error,numpy as np,pandas as pd,warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
from astropy.io import fits
from first import load,cuts
S3='https://stpubdata.s3.amazonaws.com/'
def get(u):
    for k in range(5):
        try: return urllib.request.urlopen(u,timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code in (403,404): return None
        except Exception: pass
        time.sleep(1+2*k)
    return None
def key(g,s,c,k):
    z='00'+str(int(g)); return f'mast/hlsp/tglc/s{s:04d}/cam{c}-ccd{k}/{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:16]}/hlsp_tglc_tess_ffi_gaiaid-{int(g)}-s{s:04d}-cam{c}-ccd{k}_tess_v1_llc.fits'
def lc(g,s,c,k):
    b=get(S3+key(g,s,c,k))
    if b is None: return None
    try:
        h=fits.open(io.BytesIO(b)); d=h[1].data; q=(d['TESS_flags']==0)&(d['TGLC_flags']==0)&np.isfinite(d['time']); t=np.array(d['time'],float)[q]; a=np.array(d['cal_aper_flux'],float)[q]; p=np.array(d['cal_psf_flux'],float)[q]
    except Exception: return None
    def sg(x): z=np.diff(x[np.isfinite(x)]); return 1.4826*np.median(np.abs(z-np.median(z)))/1.414 if len(z)>100 else np.inf
    sa,sp=sg(a),sg(p); return dict(sec=s,cam=c,ccd=k,t=t,aper=a,psf=p,sa=sa,sp=sp,use='psf' if sp<sa else 'aper')
def join(L,kind='best'):
    T=[];F=[];W=[];S=[]
    for l in L:
        f=l[l['use']] if kind=='best' else l[kind]; s=(l['sp'] if (kind=='psf' or (kind=='best' and l['use']=='psf')) else l['sa'])
        if not np.isfinite(s) or s<=0: continue
        g=np.isfinite(f); t=l['t'][g]; y=f[g]-np.median(f[g]); k=(y<4*s)&(y>-6*s-0.06); t=t[k]; y=y[k]; T.append(t);F.append(y);W.append(np.full(len(t),1/s**2));S.append(np.full(len(t),l['sec']))
    return (np.concatenate(T),np.concatenate(F),np.concatenate(W),np.concatenate(S)) if T else (np.array([]),)*4
def ephem(t,y,w,P0,dur,dP,over=5.0):
    tr=t.min(); x=t-tr; Tb=x.max(); q=dur/P0; best=(0,P0,tr,dur); n=int(2*dP/(q*P0*P0/(over*Tb)))+1; Ps=np.linspace(P0-dP,P0+dP,max(n,3)); nb=int(max(40,min(400,6/q))); W=w.sum(); m=(w*y).sum()/W; wy=w*(y-m); ds=sorted(set(max(2,int(round(q*nb*f))) for f in (0.6,0.8,1.0,1.25,1.5)))
    for P in Ps:
        b=((x/P)%1*nb).astype(int); b[b==nb]=nb-1; S=np.bincount(b,wy,nb); R=np.bincount(b,w,nb); S=np.concatenate([[0],np.cumsum(np.concatenate([S,S]))]); R=np.concatenate([[0],np.cumsum(np.concatenate([R,R]))])
        for d in ds:
            s=S[d:nb+d]-S[:nb]; r=R[d:nb+d]-R[:nb]; c=np.where((s<0)&(r>0),s*s/(r*(1-r/W)+1e-30),0); j=c.argmax()
            if c[j]>best[0]: best=(c[j],P,tr+(j+d/2)/nb*P,d/nb*P)
    return dict(snr=np.sqrt(best[0]),P=best[1],t0=best[2],dur=best[3])
ph=lambda t,P,t0:(t-t0+P/2)%P-P/2
def box(t,y,w,P,t0,dur,out=2.5):
    x=ph(t,P,t0); i=np.abs(x)<dur/2; o=(np.abs(x)>dur*0.75)&(np.abs(x)<dur*out)
    if i.sum()<2 or o.sum()<3: return np.nan,np.nan,int(i.sum())
    return (w[o]*y[o]).sum()/w[o].sum()-(w[i]*y[i]).sum()/w[i].sum(),np.sqrt(1/w[i].sum()+1/w[o].sum()),int(i.sum())
def test(r,L):
    t,y,w,s=join(L)
    if len(t)<300: return None
    o=dict(tic=int(r['tic']),gaia=int(r['gaia']),known=int(r['known']),ra=r['ra'],dec=r['dec'],T=r['T'],G=r['G'],bprp=r['BP']-r['RP'],src=r['src'],P1=r['P'],snr1=r['snr'],sde1=r['sde'],dep1=r['depth'])
    # period first from each sector list period; the grid over years needs the period to a few 1e-5, so go coarse to fine
    e=ephem(t,y,w,r['P'],r['dur'],dP=(0.0045 if len(L)>1 else 0.003)*max(1,r['P']/1.5)); o.update(e); P,t0,du=e['P'],e['t0'],e['dur']; d,ed,_=box(t,y,w,P,t0,du); o['depth'],o['edepth']=d,ed
    # the search stopped at 2.2 days: a longer year shows up at a half or a third of it, with dips missing
    o['mult']=1
    for k in (2,3,2):
        z=[box(t,y,w,k*P,t0+j*P,du) for j in range(k)]; v=np.array([x[0] for x in z]); e_=np.array([x[1] for x in z])
        if not np.isfinite(v).all(): break
        j=int(v.argmax()); rest=[i for i in range(k) if i!=j]
        if v[j]>6*e_[j] and all(v[i]<0.3*v[j] and v[i]<4*e_[i]+0.1*v[j] for i in rest) and k*P<7:
            e=ephem(t,y,w,k*P,du,dP=0.0006*k); 
            if e['snr']<0.8*v[j]/e_[j]: continue
            o.update(e); o['mult']*=k; P,t0,du=e['P'],e['t0'],e['dur']; d,ed,_=box(t,y,w,P,t0,du); o['depth'],o['edepth']=d,ed
    us=sorted(set(s)); ds=[box(t[s==k],y[s==k],w[s==k],P,t0,du) for k in us]
    # red noise: the same box at 80 other phases, per star
    f=np.linspace(0,1,82)[1:-1]; f=f[(np.abs(f)>1.2*du/P)&(np.abs(f-1)>1.2*du/P)&(np.abs(f-.5)>1.2*du/P)]; z=np.array([box(t,y,w,P,t0+a*P,du)[:2] for a in f]); z=z[np.isfinite(z[:,0])]; beta=max(1.0,1.4826*np.median(np.abs(z[:,0]-np.median(z[:,0])))/np.median(z[:,1])) if len(z)>20 else 1.0; o['beta']=beta; o['snr_red']=d/(ed*beta); o['rival']=np.nanmax(z[:,0])/d if len(z) else np.nan
    o['nsec']=len(us); o['nsec_ok']=sum(1 for x in ds if x[1]>0 and x[0]/x[1]>4); o['nsec_bad']=sum(1 for x in ds if np.isfinite(x[0]) and x[0]<0.5*d-2*x[1]*min(beta,2)); o['persec']=' '.join(f'{int(k)}:{x[0]*1e3:.1f}+-{x[1]*1e3:.1f}' for k,x in zip(us,ds))
    a=box(t,y,w,2*P,t0,du); b=box(t,y,w,2*P,t0+P,du); o['odd'],o['even']=a[0],b[0]; o['oe']=abs(a[0]-b[0])/np.hypot(a[1],b[1])/beta; q=box(t,y,w,P,t0+P/2,du); o['sec05'],o['esec']=q[0],q[1]*beta
    x=ph(t,P,t0); q=np.abs(x)>0.6*du; g=2*np.pi*x[q]/P; A=np.vstack([np.ones(q.sum()),np.cos(g),np.sin(g),np.cos(2*g),np.sin(2*g)]).T; sw=np.sqrt(w[q]); co=np.linalg.lstsq(A*sw[:,None],y[q]*sw,rcond=None)[0]; C=np.linalg.inv((A*w[q][:,None]).T@A); o['c1'],o['s1'],o['c2'],o['s2']=co[1:]; o['ec2']=np.sqrt(C[3,3])*beta
    for k in ('aper','psf'):
        t2,y2,w2,s2=join(L,k); o['d_'+k]=box(t2,y2,w2,P,t0,du)[0] if len(t2)>200 else np.nan
    return o
def flag(a):
    r=a.d_aper/a.d_psf; return (a.snr>10)&(a.snr_red>7)&(a.nsec_bad<=np.floor(0.17*a.nsec))&((a.nsec_ok>=2)|(a.nsec==1))&((a.oe<3.5)|(abs(a.odd-a.even)<0.15*a.depth))&((a.sec05<4*a.esec)|(a.sec05<0.1*a.depth))&((r.isna())|((r>0.5)&(r<2)))&(a.depth>0.002)&(a.depth<0.05)&((abs(a.c2)<0.06*a.depth)|(abs(a.c2)<3*a.ec2))&(a.dur*24<4)&(a.rival<0.6)
def star(j):
    r,ps=j
    with cf.ThreadPoolExecutor(6) as ex: L=[x for x in ex.map(lambda p:lc(r['gaia'],*p),ps) if x is not None]
    try: return test(r,L) if L else None
    except Exception as e: return None
def point(c,smax=55):
    from tess_stars2px import tess_stars2px_function_entry as px
    o=px(np.arange(len(c)),c.ra.values,c.dec.values); D={i:[] for i in range(len(c))}
    for i,s,k,q in zip(o[0],o[3],o[4],o[5]):
        if 0<s<=smax: D[int(i)].append((int(s),int(k),int(q)))
    return D
if __name__=='__main__':
    path=sys.argv[1]; name=os.path.basename(path)[:-4]; only=set(map(int,sys.argv[2].split(','))) if len(sys.argv)>2 else None; t=time.time()
    d=load(path); d=d[(d['T']>=13.3)&(d['T']<=15.4)]; d['src']=name; c,n=cuts(d,'new'); J=set(map(int,open('judged.txt').read().split())) if os.path.exists('judged.txt') else set()
    if only: c=d[d.tic.isin(only)]
    else: c=c[~c.tic.isin(J)]
    c=c.reset_index(drop=True); D=point(c); jobs=[(c.loc[i].to_dict(),D[i]) for i in range(len(c))]
    with Pool(4) as p: R=[x for x in p.imap_unordered(star,jobs,chunksize=2) if x]
    a=pd.DataFrame(R); a['ok']=flag(a); a.to_csv(f'A_{name}{"_test" if only else ""}.csv',index=False); print(time.strftime('%H:%M:%S'),name,n['no louder twin'],'after the gentler cuts,',len(c),'not judged before,',sum(map(len,D.values())),'light curves,',len(a),'checked,',int(a.ok.sum()),'pass | %.0f s'%(time.time()-t),flush=True)
    if only: print(a.drop(columns=['gaia','ra','dec','known','G','src','persec']).T.to_string())
