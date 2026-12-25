import numpy as np, pandas as pd, urllib.request, urllib.parse, io, os, json, warnings, time, hashlib
warnings.filterwarnings('ignore')
from astropy.io import fits
from gaia import tap, tapdf
from tess_stars2px import tess_stars2px_function_entry as px
S3='https://stpubdata.s3.amazonaws.com/'
CD='/home/claude/east/cache'; CD0='/home/claude/cache'; os.makedirs(CD,exist_ok=True)  # east copy: write only here, shared cache is read-only
def get(url,t=90,tries=4,cache=True):
    hx=hashlib.md5(url.encode()).hexdigest(); fn=f'{CD}/{hx}'
    if cache and os.path.exists(fn): return open(fn,'rb').read()
    if cache and os.path.exists(f'{CD0}/{hx}'): return open(f'{CD0}/{hx}','rb').read()
    for k in range(tries):
        try:
            b=urllib.request.urlopen(url,timeout=t).read()
            if cache:
                tmp=f'{fn}.{os.getpid()}.tmp'; open(tmp,'wb').write(b); os.replace(tmp,fn)
            return b
        except urllib.error.HTTPError as e:
            if e.code in (403,404): return None
        except Exception as e: pass
        time.sleep(2+4*k)
    return None
def tglc_key(g,sec,cam,ccd):
    z='00'+str(int(g))
    return f'mast/hlsp/tglc/s{sec:04d}/cam{cam}-ccd{ccd}/{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:16]}/hlsp_tglc_tess_ffi_gaiaid-{int(g)}-s{sec:04d}-cam{cam}-ccd{ccd}_tess_v1_llc.fits'
def sectors(ra,dec,smax=55):
    o=px(1,ra,dec); return [(int(s),int(c),int(k)) for s,c,k in zip(o[3],o[4],o[5]) if 0<s<=smax]
def lcs(g,ra,dec,smax=55):
    out=[]
    for s,c,k in sectors(ra,dec,smax):
        b=get(S3+tglc_key(g,s,c,k))
        if b is None: continue
        h=fits.open(io.BytesIO(b)); d=h[1].data
        q=(d['TESS_flags']==0)&(d['TGLC_flags']==0)&np.isfinite(d['time'])
        t=np.array(d['time'],float)[q]; a=np.array(d['cal_aper_flux'],float)[q]; p=np.array(d['cal_psf_flux'],float)[q]; ra_=np.array(d['aperture_flux'],float)[q]; rp=np.array(d['psf_flux'],float)[q]
        def sg(x):
            z=np.diff(x[np.isfinite(x)]); return 1.4826*np.median(np.abs(z-np.median(z)))/1.414 if len(z)>100 else np.inf
        sa,sp=sg(a),sg(p); 
        out.append(dict(sec=s,cam=c,ccd=k,t=t,aper=a,psf=p,raper=ra_,rpsf=rp,sa=sa,sp=sp,use='psf' if sp<sa else 'aper',cad=float(np.median(np.diff(t))),T=h[0].header['TESSMAG'],near=h[1].header.get('NEAREDGE')))
    return out
def join(L,kind='best',clip=True):
    T=[];F=[];W=[];S=[]
    for l in L:
        f=l[l['use']] if kind=='best' else l[kind]; s=(l['sp'] if (kind=='psf' or (kind=='best' and l['use']=='psf')) else l['sa'])
        if not np.isfinite(s) or s<=0: continue
        g=np.isfinite(f); t=l['t'][g]; y=f[g]-np.median(f[g])
        if clip:
            k=(y<4*s)&(y>-6*s-0.06); t=t[k]; y=y[k]
        T.append(t);F.append(y);W.append(np.full(len(t),1/s**2));S.append(np.full(len(t),l['sec']))
    return (np.concatenate(T),np.concatenate(F),np.concatenate(W),np.concatenate(S)) if T else (np.array([]),)*4
def ephem(t,y,w,P0,dur,dP=0.004,over=5.0):
    """joint fine box search around P0"""
    tr=t.min(); x=t-tr; Tb=x.max(); q=dur/P0; best=(0,)
    n=int(2*dP/(q*P0*P0/(over*Tb)))+1; Ps=np.linspace(P0-dP,P0+dP,max(n,3)); nb=int(max(40,min(400,6/q)))
    W=w.sum(); m=(w*y).sum()/W; wy=w*(y-m)
    ds=sorted(set(max(2,int(round(q*nb*f))) for f in (0.6,0.8,1.0,1.25,1.5)))
    for P in Ps:
        b=((x/P)%1*nb).astype(int); b[b==nb]=nb-1
        S=np.bincount(b,wy,nb); R=np.bincount(b,w,nb); S=np.concatenate([[0],np.cumsum(np.concatenate([S,S]))]); R=np.concatenate([[0],np.cumsum(np.concatenate([R,R]))])
        for d in ds:
            s=S[d:nb+d]-S[:nb]; r=R[d:nb+d]-R[:nb]; c=np.where((s<0)&(r>0),s*s/(r*(1-r/W)+1e-30),0); j=c.argmax()
            if c[j]>best[0]: best=(c[j],P,tr+(j+d/2)/nb*P,d/nb*P)
    return dict(snr=np.sqrt(best[0]),P=best[1],t0=best[2],dur=best[3])
def ph(t,P,t0): return (t-t0+P/2)%P-P/2
def box(t,y,w,P,t0,dur,out=2.5):
    x=ph(t,P,t0); i=np.abs(x)<dur/2; o=(np.abs(x)>dur*0.75)&(np.abs(x)<dur*out)
    if i.sum()<2 or o.sum()<3: return np.nan,np.nan,int(i.sum())
    return (w[o]*y[o]).sum()/w[o].sum()-(w[i]*y[i]).sum()/w[i].sum(), np.sqrt(1/w[i].sum()+1/w[o].sum()), int(i.sum())
def gaia_ids(dr3):
    m=tapdf(f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(str(int(x)) for x in dr3)})")
    m['ok']=m.probable_match.astype(str).str.lower().isin(['true','t','1']); m=m.sort_values(['dr3_source_id','ok','angular_distance'],ascending=[True,False,True]).drop_duplicates('dr3_source_id'); return dict(zip(m.dr3_source_id,m.source_id))
def gaia_epoch(sid):
    u='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode({'RETRIEVAL_TYPE':'EPOCH_PHOTOMETRY','ID':f'Gaia DR4 {int(sid)}','RELEASE':'Gaia DR4','FORMAT':'csv','DATA_STRUCTURE':'DATAMODEL_STANDARD'})
    b=get(u,120)
    if not b: return None
    try: d=pd.read_csv(io.BytesIO(b))
    except Exception: return None
    # Gaia times: days since J2010.0 (BJD_TCB - 2455197.5). TCB runs ahead of TDB by ~19 s here, negligible. BTJD = BJD-2457000
    d['btjd']=d.g_obs_time+2455197.5-2457000.0-19.5/86400
    return d
def ztf(ra,dec,rad=1.5):
    r=[]
    for b in ('g','r','i'):
        x=get(f'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra:.6f}+{dec:.6f}+{rad/3600:.6f}&BANDNAME={b}&FORMAT=csv&BAD_CATFLAGS_MASK=32768',150)
        if x:
            try: d=pd.read_csv(io.BytesIO(x)); r.append(d)
            except Exception: pass
    if not r: return None
    d=pd.concat(r,ignore_index=True); return d if len(d) else None
def gaia_product(sid,rt,t=200,tries=3):
    u='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode({'RETRIEVAL_TYPE':rt,'ID':f'Gaia DR4 {int(sid)}','RELEASE':'Gaia DR4','FORMAT':'csv','DATA_STRUCTURE':'DATAMODEL_STANDARD'})
    b=get(u,t,tries)
    if not b: return None
    try: return pd.read_csv(io.BytesIO(b))
    except Exception: return None
