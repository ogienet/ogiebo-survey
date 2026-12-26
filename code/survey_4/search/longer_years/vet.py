
"""Checks for dips found by the search. Same rules as the first survey (vet1, stageA, showA, stageA2, flagA2), rebuilt for this computer."""
import numpy as np, pandas as pd, io, os, sys, time, json, urllib.request, urllib.parse, urllib.error, concurrent.futures as cf, warnings, zipfile, glob
warnings.filterwarnings('ignore')
from astropy.io import fits
N=os.path.dirname(os.path.abspath(__file__))+'/'; S3='https://stpubdata.s3.amazonaws.com/'; MAIN='/home/claude/north/work/'
def say(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
def get(u,t=90,tries=5):
    for k in range(tries):
        try: return urllib.request.urlopen(u,timeout=t).read()
        except urllib.error.HTTPError as e:
            if e.code in (403,404): return None
        except Exception: pass
        time.sleep(1+3*k)
    return None
def ph(t,P,t0): return (t-t0+P/2)%P-P/2
def box(t,y,w,P,t0,dur,out=2.5):
    x=ph(t,P,t0); i=np.abs(x)<dur/2; o=(np.abs(x)>dur*0.75)&(np.abs(x)<dur*out)
    if i.sum()<2 or o.sum()<3: return np.nan,np.nan,int(i.sum())
    return (w[o]*y[o]).sum()/w[o].sum()-(w[i]*y[i]).sum()/w[i].sum(), np.sqrt(1/w[i].sum()+1/w[o].sum()), int(i.sum())
def ephem(t,y,w,P0,dur,dP=0.004,over=5.0):
    tr=t.min(); x=t-tr; Tb=x.max(); q=dur/P0; best=(0,P0,tr,dur); n=int(2*dP/(q*P0*P0/(over*Tb)))+1; Ps=np.linspace(P0-dP,P0+dP,max(n,3)); nb=int(max(40,min(400,6/q))); W=w.sum(); m=(w*y).sum()/W; wy=w*(y-m)
    ds=sorted(set(max(2,int(round(q*nb*f))) for f in (0.6,0.8,1.0,1.25,1.5)))
    for P in Ps:
        b=((x/P)%1*nb).astype(int); b[b==nb]=nb-1; S=np.bincount(b,wy,nb); R=np.bincount(b,w,nb); S=np.concatenate([[0],np.cumsum(np.concatenate([S,S]))]); R=np.concatenate([[0],np.cumsum(np.concatenate([R,R]))])
        for d in ds:
            s=S[d:nb+d]-S[:nb]; r=R[d:nb+d]-R[:nb]; c=np.where((s<0)&(r>0),s*s/(r*(1-r/W)+1e-30),0); j=c.argmax()
            if c[j]>best[0]: best=(c[j],P,tr+(j+d/2)/nb*P,d/nb*P)
    return dict(snr=np.sqrt(best[0]),P=best[1],t0=best[2],dur=best[3])
# ---------- first cuts on one field's table ----------
def readf(fn,**k):
    d=pd.read_csv(fn,on_bad_lines='skip',**k)
    for c in d.columns: d[c]=pd.to_numeric(d[c],errors='coerce')
    return d
def first_cuts(name):
    """years of 2.2 to 10 days: same idea as for the short years, with limits widened for longer transits; stars whose short-year dip is as strong are left to the short-year list"""
    L=readf(MAIN+name+'_long.csv').dropna(subset=['P','snr','depth','ra','dec']).drop_duplicates('gaia'); S=readf(MAIN+name+'.csv',usecols=['gaia','P','snr','sde']).dropna(subset=['P','snr']).drop_duplicates('gaia').rename(columns=dict(P='Ps',snr='snrs',sde='sdes'))
    d=L.merge(S,on='gaia',how='left'); d['src']=name; g=d[d.snr>8].copy(); bad=np.zeros(len(g),bool)
    for k,idx in g.groupby('ccd').indices.items():
        P=g.P.values[idx]; o=np.argsort(P); Ps=P[o]; w=0.004; n=np.searchsorted(Ps,Ps*(1+w))-np.searchsorted(Ps,Ps*(1-w)); lim=max(8,4*len(Ps)*2*w/np.log(10/2.2)); b=np.zeros(len(P),bool); b[o]=n>lim; bad[idx]=b
    g['crowdP']=bad; odd=np.abs(g.dodd-g.deven); eodd=np.hypot(g.eodd,g.eeven); rat=g.dalt/g.depth
    cut={'depth':(g.depth>0.0025)&(g.depth<0.045),'snr':(g.snr>9)&(g.sde>5.0),'not a short year':~(g.snrs*1.12>g.snr),'crowdP':~g.crowdP|(g.snr>20),'twophot':(rat.isna())|((rat>0.5)&(rat<1.7)),'oddeven':(odd<3.2*eodd)|(odd<0.12*g.depth)|(g.ntr<4),'second':(g.dsec<4*g.esec)|(g.dsec<0.1*g.depth),'dur':(g.durh>0.9)&(g.durh<7.0)&(g.durh<4.6*(g.P/3)**(1/3)+1.2),'ntr':(g.ntr>=3)&(g.maxfrac<0.62),'ell':(np.abs(g.c2)<0.12*g.depth)|(np.abs(g.c2)<3*g.edepth*0.5),'sin':(np.hypot(g.c1,g.s1)<0.35*g.depth)|(np.hypot(g.c1,g.s1)<3*g.edepth*0.6)}
    ok=np.ones(len(g),bool); n=[len(d),len(g)]
    for v in cut.values(): ok&=v.values; n.append(int(ok.sum()))
    c=g[ok].copy()
    # new for crowded fields: another searched star within 3 arcmin has the same period (or twice/half) and loses more light -> the dip belongs to that star
    from scipy.spatial import cKDTree
    xyz=lambda a,b: np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)),np.cos(np.radians(b))*np.sin(np.radians(a)),np.sin(np.radians(b))]
    e=d[(d.snr>7)&(d.depth>0)]; T=cKDTree(xyz(e.ra.values,e.dec.values)); L=e.depth.values*10**(-0.4*e['T'].values); near=[]
    for r,x in zip(c.itertuples(),xyz(c.ra.values,c.dec.values)):
        j=np.array(T.query_ball_point(x,np.radians(3/60.))); j=j[e.gaia.values[j]!=r.gaia]; q=e.P.values[j]/r.P if len(j) else np.array([]); same=np.min([np.abs(q/z-1) for z in (.5,1,2)],axis=0)<0.0025 if len(j) else np.array([],bool)
        near.append((int(same.sum()),bool((L[j][same]>1.15*r.depth*10**(-0.4*r.T)).any()) if len(j) else False))
    c['ntwin']=[a for a,b in near]; c['blend']=[b for a,b in near]; n.append(int((~c.blend&(c.ntwin<3)).sum())); return d,c,dict(zip(['rows','snr>8']+list(cut)+['no louder twin'],n))
# ---------- other TESS sectors, from the same light-curve product ----------
def tglc_key(g,sec,cam,ccd):
    z='00'+str(int(g)); return f'mast/hlsp/tglc/s{sec:04d}/cam{cam}-ccd{ccd}/{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:16]}/hlsp_tglc_tess_ffi_gaiaid-{int(g)}-s{sec:04d}-cam{cam}-ccd{ccd}_tess_v1_llc.fits'
def pointings(c,smax=55):
    from tess_stars2px import tess_stars2px_function_entry as px
    c=c.reset_index(drop=True); o=px(np.arange(len(c)),c.ra.values,c.dec.values); D={i:[] for i in range(len(c))}
    for i,s,k,q in zip(o[0],o[3],o[4],o[5]):
        if 0<s<=smax: D[int(i)].append((int(s),int(k),int(q)))
    return D
def lc1(g,s,c,k):
    b=get(S3+tglc_key(g,s,c,k))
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
def common(o,t,y,w,s,P,t0,du,bad=(0.5,2.0)):
    us=sorted(set(s)); ds=[box(t[s==k],y[s==k],w[s==k],P,t0,du) for k in us]; d=o['depth']; o['persec']=' '.join(f'{int(k)}:{x[0]*1e3:.1f}+-{x[1]*1e3:.1f}' for k,x in zip(us,ds)); o['nsec']=len(us); o['nsec_ok']=sum(1 for x in ds if x[1]>0 and x[0]/x[1]>4); o['nsec_bad']=sum(1 for x in ds if np.isfinite(x[0]) and x[0]<bad[0]*d-bad[1]*x[1])
    a=box(t,y,w,2*P,t0,du); b=box(t,y,w,2*P,t0+P,du); o['odd'],o['even']=a[0],b[0]; o['oe_sig']=abs(a[0]-b[0])/np.hypot(a[1],b[1]); z=box(t,y,w,P,t0+P/2,du); o['sec05'],o['esec']=z[0],z[1]
    x=ph(t,P,t0); q=np.abs(x)>0.6*du; f=2*np.pi*x[q]/P; A=np.vstack([np.ones(q.sum()),np.cos(f),np.sin(f),np.cos(2*f),np.sin(2*f)]).T; sw=np.sqrt(w[q]); co=np.linalg.lstsq(A*sw[:,None],y[q]*sw,rcond=None)[0]; C=np.linalg.inv((A*w[q][:,None]).T@A); o['c1'],o['s1'],o['c2'],o['s2']=co[1:]; o['ec2']=np.sqrt(C[3,3])
    i=np.abs(x)<du/6; oo=(np.abs(x)>du*0.75)&(np.abs(x)<du*2.5); o['dmid']=np.average(y[oo],weights=w[oo])-(np.average(y[i],weights=w[i]) if i.sum()>1 else np.nan); return o
def testA(r,L):
    t,y,w,s=join(L)
    if len(t)<300: return None
    o=dict(tic=int(r.tic),gaia=int(r.gaia),known=int(r.known),ra=r.ra,dec=r.dec,T=r['T'],G=r.G,bprp=r.BP-r.RP,src=r.src,P1=r.P,snr1=r.snr,dep1=r.depth,ntwin=int(r.ntwin)); e=ephem(t,y,w,r.P,r.dur,dP=0.006*max(1,r.P/1.5)); o.update(e); P,t0,du=e['P'],e['t0'],e['dur']; o['depth'],o['edepth'],_=box(t,y,w,P,t0,du); common(o,t,y,w,s,P,t0,du)
    for k in ('aper','psf'):
        t2,y2,w2,s2=join(L,k); o['d_'+k]=box(t2,y2,w2,P,t0,du)[0] if len(t2)>200 else np.nan
    return o
def flagA(a):
    r=a.d_aper/a.d_psf; return (a.snr>10)&(a.nsec_bad==0)&((a.oe_sig<3.5)|(abs(a.odd-a.even)<0.1*a.depth))&((a.sec05<4*a.esec)|(a.sec05<0.1*a.depth))&((r.isna())|((r>0.5)&(r<2)))&(a.depth>0.002)&(a.depth<0.05)&((abs(a.c2)<0.06*a.depth)|(abs(a.c2)<3*a.ec2))&(a.dur*24<7.5)
def stageA(name,nthread=24):
    t=time.time(); d,c,n=first_cuts(name); say(name,'first cuts',n); c=c[~c.blend&(c.ntwin<3)].reset_index(drop=True); D=pointings(c); jobs=[(i,)+x for i in D for x in D[i]]; R={i:[] for i in D}
    with cf.ThreadPoolExecutor(nthread) as ex:
        for (i,*_),l in zip(jobs,ex.map(lambda j:lc1(c.gaia[j[0]],*j[1:]),jobs)):
            if l is not None: R[i].append(l)
    out=[]
    for i in range(len(c)):
        try:
            o=testA(c.loc[i],R[i])
            if o: out.append(o)
        except Exception as e: say('ERR',int(c.tic[i]),repr(e)[:100])
    a=pd.DataFrame(out)
    if len(a): a['okA']=flagA(a)
    a.to_csv(N+f'A_{name}.csv',index=False); say(name,len(jobs),'light curves read;',len(a),'stars checked;',int(a.okA.sum()) if len(a) else 0,'pass; dip seen in two or more sectors:',int((a.okA&(a.nsec_ok>=2)).sum()) if len(a) else 0,f'| {time.time()-t:.0f} s'); return a
if __name__=='__main__':
    os.nice(5); want=['s%04d-cam%d'%tuple(map(int,x.split('-'))) for x in sys.argv[1:]]
    while want:
        for w in list(want):
            if os.path.exists(MAIN+w+'.done'):
                try: stageA(w)
                except Exception as e: say(w,'FAILED',repr(e)[:300])
                want.remove(w)
        if want: time.sleep(30)
    say('STAGE A DONE')
