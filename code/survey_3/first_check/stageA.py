# multi-sector TESS check for every first-pass detection, in parallel
import sys, concurrent.futures as cf; from vetlib import *
c=pd.read_csv('work/pass1.csv'); fn='work/stageA.csv'; done=set()
if os.path.exists(fn): old=pd.read_csv(fn); done=set(old.gaia)
c=c[~c.gaia.isin(done)].drop_duplicates('gaia'); print(len(c),'new to check',flush=True)
def load(r):
    try: return r,lcs(r.gaia,r.ra,r.dec)
    except Exception as e: return r,None
def test(r,L):
    t,y,w,s=join(L)
    if len(t)<300: return None
    o=dict(tic=int(r.tic),gaia=int(r.gaia),known=int(r.known),ra=r.ra,dec=r.dec,T=r['T'],G=r.G,bprp=r.BP-r.RP,src=r.src,P1=r.P,snr1=r.snr,dep1=r.depth,secs=' '.join(str(l['sec']) for l in L))
    e=ephem(t,y,w,r.P,r.dur,dP=(0.0045 if len(L)>1 else 0.003)*max(1,r.P/1.5)); o.update(e); P,t0,du=e['P'],e['t0'],e['dur']
    d,ed,n=box(t,y,w,P,t0,du); o['depth']=d;o['edepth']=ed
    us=sorted(set(s)); ds=[box(t[s==k],y[s==k],w[s==k],P,t0,du) for k in us]
    o['persec']=' '.join(f'{int(k)}:{x[0]*1e3:.1f}+-{x[1]*1e3:.1f}' for k,x in zip(us,ds)); o['nsec']=len(us)
    o['nsec_ok']=sum(1 for x in ds if x[0]/x[1]>4); o['nsec_bad']=sum(1 for x in ds if np.isfinite(x[0]) and x[0]<0.5*d-2*x[1])
    a=box(t,y,w,2*P,t0,du); b=box(t,y,w,2*P,t0+P,du); o['odd'],o['even']=a[0],b[0]; o['oe_sig']=abs(a[0]-b[0])/np.hypot(a[1],b[1])
    z=box(t,y,w,P,t0+P/2,du); o['sec05'],o['esec']=z[0],z[1]
    for k in ('aper','psf'):
        t2,y2,w2,s2=join(L,k)
        if len(t2)>200: o['d_'+k]=box(t2,y2,w2,P,t0,du)[0]
    # harmonics out of transit
    x=ph(t,P,t0); q=np.abs(x)>0.6*du; f=2*np.pi*x[q]/P; A=np.vstack([np.ones(q.sum()),np.cos(f),np.sin(f),np.cos(2*f),np.sin(2*f)]).T; sw=np.sqrt(w[q]); co,_,_,_=np.linalg.lstsq(A*sw[:,None],y[q]*sw,rcond=None); C=np.linalg.inv((A*w[q][:,None]).T@A)
    o['c1'],o['s1'],o['c2'],o['s2']=co[1:]; o['ec2']=np.sqrt(C[3,3])
    # shape: depth of the middle third compared with the whole box (flat bottom vs V)
    i=np.abs(x)<du/6; o['dmid']=np.average(y[(np.abs(x)>du*0.75)&(np.abs(x)<du*2.5)],weights=w[(np.abs(x)>du*0.75)&(np.abs(x)<du*2.5)])-(np.average(y[i],weights=w[i]) if i.sum()>1 else np.nan)
    return o
R=[]
with cf.ThreadPoolExecutor(12) as ex:
    for k,(r,L) in enumerate(ex.map(load,[r for _,r in c.iterrows()])):
        if not L: continue
        try:
            o=test(r,L)
            if o: R.append(o)
        except Exception as e: print('ERR',int(r.tic),repr(e)[:120])
d=pd.DataFrame(R)
if done: d=pd.concat([old,d],ignore_index=True)
d.to_csv(fn,index=False); print('total',len(d))
