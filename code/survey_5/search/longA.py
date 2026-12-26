# Long-year search of the first survey's fields, stage A: the first cuts of Survey IV's long years, then every TGLC sector of each star together,
# with the error scaling and the "one weak sector in six" rule of the second look
import sys,os,time,glob,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'/home/claude/deep')
import concurrent.futures as cf
from multiprocessing import Pool
from deepA import lc,join,ephem,ph,box,point
from scipy.spatial import cKDTree
H='/home/claude/'; D=H+'s5/'
def short(name):
    for w in ('work','belt/work','east/work','north/work'):
        if os.path.exists(H+f'{w}/{name}.csv'): return H+f'{w}/{name}.csv'
def readf(fn,**k):
    d=pd.read_csv(fn,on_bad_lines='skip',low_memory=False,**k)
    for c in d.columns: d[c]=pd.to_numeric(d[c],errors='coerce')
    return d
def first_cuts(name):
    L=readf(D+f'work/{name}.csv').dropna(subset=['P','snr','depth','ra','dec']).drop_duplicates('gaia'); S=readf(short(name),usecols=['gaia','P','snr','sde']).dropna(subset=['P','snr']).drop_duplicates('gaia').rename(columns=dict(P='Ps',snr='snrs',sde='sdes'))
    d=L.merge(S,on='gaia',how='left'); d['src']=name; g=d[d.snr>8].copy(); bad=np.zeros(len(g),bool)
    for k,idx in g.groupby('ccd').indices.items():
        P=g.P.values[idx]; o=np.argsort(P); Ps=P[o]; w=0.004; n=np.searchsorted(Ps,Ps*(1+w))-np.searchsorted(Ps,Ps*(1-w)); lim=max(8,4*len(Ps)*2*w/np.log(10/2.2)); b=np.zeros(len(P),bool); b[o]=n>lim; bad[idx]=b
    g['crowdP']=bad; odd=np.abs(g.dodd-g.deven); eodd=np.hypot(g.eodd,g.eeven); rat=g.dalt/g.depth
    cut={'depth':(g.depth>0.0025)&(g.depth<0.045),'snr':(g.snr>9)&(g.sde>5.0),'not a short year':~(g.snrs*1.12>g.snr),'crowdP':~g.crowdP|(g.snr>20),'twophot':(rat.isna())|((rat>0.5)&(rat<1.7)),'oddeven':(odd<3.2*eodd)|(odd<0.12*g.depth)|(g.ntr<4),'second':(g.dsec<4*g.esec)|(g.dsec<0.1*g.depth),'dur':(g.durh>0.9)&(g.durh<7.0)&(g.durh<4.6*(g.P/3)**(1/3)+1.2),'ntr':(g.ntr>=3)&(g.maxfrac<0.62),'ell':(np.abs(g.c2)<0.12*g.depth)|(np.abs(g.c2)<3*g.edepth*0.5),'sin':(np.hypot(g.c1,g.s1)<0.35*g.depth)|(np.hypot(g.c1,g.s1)<3*g.edepth*0.6)}
    ok=np.ones(len(g),bool); n=[len(d),len(g)]
    for v in cut.values(): ok&=v.values; n.append(int(ok.sum()))
    c=g[ok].copy(); xyz=lambda a,b: np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)),np.cos(np.radians(b))*np.sin(np.radians(a)),np.sin(np.radians(b))]
    e=d[(d.snr>7)&(d.depth>0)]; T=cKDTree(xyz(e.ra.values,e.dec.values)); Lt=e.depth.values*10**(-0.4*e['T'].values); near=[]
    for r,x in zip(c.itertuples(),xyz(c.ra.values,c.dec.values)):
        j=np.array(T.query_ball_point(x,np.radians(3/60.)),int); j=j[e.gaia.values[j]!=r.gaia]; q=e.P.values[j]/r.P if len(j) else np.array([]); same=np.min([np.abs(q/z-1) for z in (.5,1,2)],axis=0)<0.0025 if len(j) else np.array([],bool)
        near.append((int(same.sum()),bool((Lt[j][same]>1.15*r.depth*10**(-0.4*r.T)).any()) if len(j) else False))
    c['ntwin']=[a for a,b in near]; c['blend']=[b for a,b in near]; c=c[~c.blend&(c.ntwin<3)]; n.append(len(c)); return c,dict(zip(['rows','snr>8']+list(cut)+['no louder twin'],n))
def test(r,L):
    t,y,w,s=join(L)
    if len(t)<300: return None
    o=dict(tic=int(r['tic']),gaia=int(r['gaia']),known=int(r['known']),ra=r['ra'],dec=r['dec'],T=r['T'],G=r['G'],bprp=r['BP']-r['RP'],src=r['src'],P1=r['P'],snr1=r['snr'],sde1=r['sde'],dep1=r['depth'],ntwin=int(r['ntwin']))
    e=ephem(t,y,w,r['P'],r['dur'],dP=0.006*max(1,r['P']/1.5)); o.update(e); P,t0,du=e['P'],e['t0'],e['dur']; d,ed,_=box(t,y,w,P,t0,du); o['depth'],o['edepth']=d,ed; o['mult']=1
    for k in (2,3):          # a year longer than 10 days shows up at a half or a third of it, with dips missing
        z=[box(t,y,w,k*P,t0+j*P,du) for j in range(k)]; v=np.array([x[0] for x in z]); e_=np.array([x[1] for x in z])
        if not np.isfinite(v).all(): break
        j=int(v.argmax()); rest=[i for i in range(k) if i!=j]
        if v[j]>6*e_[j] and all(v[i]<0.3*v[j] and v[i]<4*e_[i]+0.1*v[j] for i in rest) and k*P<25:
            e=ephem(t,y,w,k*P,du,dP=0.0006*k*max(1,P/2))
            if e['snr']<0.8*v[j]/e_[j]: continue
            o.update(e); o['mult']*=k; P,t0,du=e['P'],e['t0'],e['dur']; d,ed,_=box(t,y,w,P,t0,du); o['depth'],o['edepth']=d,ed
    us=sorted(set(s)); ds=[box(t[s==k],y[s==k],w[s==k],P,t0,du) for k in us]
    f=np.linspace(0,1,82)[1:-1]; f=f[(np.abs(f)>1.2*du/P)&(np.abs(f-1)>1.2*du/P)&(np.abs(f-.5)>1.2*du/P)]; z=np.array([box(t,y,w,P,t0+a*P,du)[:2] for a in f]); z=z[np.isfinite(z[:,0])]; beta=max(1.0,1.4826*np.median(np.abs(z[:,0]-np.median(z[:,0])))/np.median(z[:,1])) if len(z)>20 else 1.0; o['beta']=beta; o['snr_red']=d/(ed*beta); o['rival']=np.nanmax(z[:,0])/d if len(z) else np.nan
    o['nsec']=len(us); o['nsec_ok']=sum(1 for x in ds if x[1]>0 and x[0]/x[1]>4); o['nsec_bad']=sum(1 for x in ds if np.isfinite(x[0]) and x[0]<0.5*d-2*x[1]*min(beta,2)); o['persec']=' '.join(f'{int(k)}:{x[0]*1e3:.1f}+-{x[1]*1e3:.1f}' for k,x in zip(us,ds))
    a=box(t,y,w,2*P,t0,du); b=box(t,y,w,2*P,t0+P,du); o['odd'],o['even']=a[0],b[0]; o['oe']=abs(a[0]-b[0])/np.hypot(a[1],b[1])/beta; q=box(t,y,w,P,t0+P/2,du); o['sec05'],o['esec']=q[0],q[1]*beta
    x=ph(t,P,t0); q=np.abs(x)>0.6*du; g=2*np.pi*x[q]/P; A=np.vstack([np.ones(q.sum()),np.cos(g),np.sin(g),np.cos(2*g),np.sin(2*g)]).T; sw=np.sqrt(w[q]); co=np.linalg.lstsq(A*sw[:,None],y[q]*sw,rcond=None)[0]; C=np.linalg.inv((A*w[q][:,None]).T@A); o['c1'],o['s1'],o['c2'],o['s2']=co[1:]; o['ec2']=np.sqrt(C[3,3])*beta
    for k in ('aper','psf'):
        t2,y2,w2,s2=join(L,k); o['d_'+k]=box(t2,y2,w2,P,t0,du)[0] if len(t2)>200 else np.nan
    return o
def flag(a):
    r=a.d_aper/a.d_psf; return (a.snr>10)&(a.snr_red>7)&(a.nsec_bad<=np.floor(0.17*a.nsec))&((a.nsec_ok>=2)|(a.nsec==1))&((a.oe<3.5)|(abs(a.odd-a.even)<0.15*a.depth)|a.oe.isna())&((a.sec05<4*a.esec)|(a.sec05<0.1*a.depth)|a.sec05.isna())&((r.isna())|((r>0.5)&(r<2)))&(a.depth>0.002)&(a.depth<0.05)&((abs(a.c2)<0.06*a.depth)|(abs(a.c2)<3*a.ec2))&(a.dur*24<7.5)&(a.rival<0.6)
def star(j):
    r,ps=j
    with cf.ThreadPoolExecutor(6) as ex: L=[x for x in ex.map(lambda p:lc(r['gaia'],*p),ps) if x is not None]
    try: return test(r,L) if L else None
    except Exception: return None
if __name__=='__main__':
    os.nice(3); want=sys.argv[1:] or [l.split()[0] for l in open(D+'fields_all.txt')][:32]
    while want:
        for name in list(want):
            if not os.path.exists(D+f'work/{name}.done'): continue
            want.remove(name)
            if os.path.exists(D+f'A_{name}.csv'): continue
            t=time.time(); c,n=first_cuts(name); c=c.reset_index(drop=True); P_=point(c); jobs=[(c.loc[i].to_dict(),P_[i]) for i in range(len(c))]
            with Pool(3) as p: R=[x for x in p.imap_unordered(star,jobs,chunksize=2) if x]
            a=pd.DataFrame(R); a['ok']=flag(a) if len(a) else []; a.to_csv(D+f'A_{name}.csv',index=False); print(time.strftime('%H:%M:%S'),name,n,'|',sum(map(len,P_.values())),'light curves,',len(a),'stars checked,',int(a.ok.sum()) if len(a) else 0,'pass | %.0f s'%(time.time()-t),flush=True)
        time.sleep(10)
    print('STAGE A DONE',flush=True)
