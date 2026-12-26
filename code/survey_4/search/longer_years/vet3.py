
"""Third checks: is the dip on this exact star, and does it look like a planet? Gaia DR4 brightness histories, ZTF ground photometry, then the survey's test battery and its fixed rules (stageB, sel, gauntlet, phasecurve, judgeB of the first survey)."""
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from vet2 import *
import re, pickle, batman
from scipy.optimize import minimize
from scipy.interpolate import BSpline
# ---------- Gaia DR4 brightness histories ----------
def fetch_gaia(ids):
    os.makedirs(N+'gaia',exist_ok=True); need=[int(s) for s in ids if pd.notna(s) and not os.path.exists(N+f'gaia/{int(s)}.csv')]
    def chunk(L):
        u='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode({'RETRIEVAL_TYPE':'EPOCH_PHOTOMETRY','ID':'Gaia DR4 '+','.join(map(str,L)),'RELEASE':'Gaia DR4','FORMAT':'csv','DATA_STRUCTURE':'DATAMODEL_STANDARD'})
        for k in range(5):
            try:
                b=urllib.request.urlopen(u,timeout=900).read(); got=set()
                if b[:2]==b'PK':
                    z=zipfile.ZipFile(io.BytesIO(b))
                    for n in z.namelist():
                        s=int(re.search(r'(\d{8,})\.csv',n)[1]); open(N+f'gaia/{s}.csv','wb').write(z.read(n)); got.add(s)
                elif len(L)==1 and b.strip(): open(N+f'gaia/{L[0]}.csv','wb').write(b); got.add(L[0])
                for s in L:
                    if s not in got: open(N+f'gaia/{s}.csv','w').write('')
                return len(got)
            except Exception as e: err=repr(e)[:120]; time.sleep(10+20*k)
        say('Gaia history failed',len(L),err); return 0
    C=[need[i:i+30] for i in range(0,len(need),30)]
    with cf.ThreadPoolExecutor(3) as ex: return len(need),sum(ex.map(chunk,C))
def epochs(s):
    fn=N+f'gaia/{int(s)}.csv'
    if not os.path.exists(fn) or os.path.getsize(fn)<200: return None
    d=pd.read_csv(fn); d['btjd']=d.g_obs_time+2455197.5-2457000.0-19.5/86400; return d
def onstar(r):
    o={}; g=epochs(r['dr4']) if pd.notna(r['dr4']) else None
    if g is None: return dict(gclass='undecided',g_nin=0)
    for band,fc in (('g','g_flux'),('bp','bp_flux'),('rp','rp_flux')):
        f=g[fc].values.astype(float); tt=g.btjd.values if band=='g' else (g[band+'_obs_time'].values.astype(float)+2455197.5-2457000.0-19.5/86400); er=g[fc+'_error'].values.astype(float); k=np.isfinite(f)&np.isfinite(er)&(er>0)&np.isfinite(tt); f=f[k];tt=tt[k];er=er[k]
        if len(f)<8: continue
        m=np.median(f); f=f/m-1; x=ph(tt,r['P'],r['t0']); i=np.abs(x)<0.40*r['dur']; oo=np.abs(x)>0.70*r['dur']; b=np.median(f[oo]); sc=max(1.4826*np.median(np.abs(f[oo]-b)),np.median(er/m)); o[band+'_nin']=int(i.sum()); o[band+'_n']=len(f); o[band+'_sc']=sc
        if i.sum(): d=b-f[i]; o[band+'_dep']=np.mean(d); o[band+'_sig']=o[band+'_dep']/(sc/np.sqrt(i.sum()))
    q=lambda n: o.get(n,np.nan); err=q('g_sc')/np.sqrt(max(1,o.get('g_nin',0))); R=q('g_dep')/r['depth']
    if o.get('g_nin',0)>=2 and q('g_dep')+3*err<0.45*r['depth']: c='off-star'
    elif q('g_dep')>0.06 and q('g_sig')>8: c='stellar eclipse'
    elif q('g_sc')>1.5*r['depth'] and q('g_sc')>0.02: c='variable'
    else: c='on-star' if (q('g_sig')>=4 and 0.5<=R<=1.9) else 'undecided'
    o['gclass']=c; return o
# ---------- ZTF ----------
def ztf(t,ra,dec):
    fn=N+f'ztf/{t}.csv'
    if not os.path.exists(fn):
        b=get(f'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra:.6f}+{dec:.6f}+{1.5/3600:.6f}&FORMAT=csv&BAD_CATFLAGS_MASK=32768',400,4)
        if b is None: return None
        open(fn,'wb').write(b)
    try: d=pd.read_csv(fn)
    except Exception: return None
    if not len(d) or 'hjd' not in d: return None
    return pd.DataFrame(dict(t=d.hjd-2457000+69.2/86400,mag=d.mag,err=d.magerr,flag=d.catflags,fid=d.filtercode.map({'zg':1,'zr':2,'zi':3}),oid=d.oid))
def series(z,fid):
    X=[];F=[];E=[]; q=z[(z.fid==fid)&((z.flag.astype(int)&32768)==0)&np.isfinite(z.mag)]
    for o,k in q.groupby('oid'):
        if len(k)<20: continue
        f=10**(-0.4*(k.mag.values-np.median(k.mag.values)))-1; X.append(k.t.values);F.append(f);E.append(k.err.values)
    if not X: return None
    X=np.concatenate(X);F=np.concatenate(F);E=np.concatenate(E); s=1.4826*np.median(np.abs(F-np.median(F))); g=np.abs(F)<5*s+0.06; return X[g],F[g],E[g]
# ---------- the battery ----------
def LD(T):
    g=[(6000,dict(T=(.30,.26),g=(.55,.21),r=(.38,.27),i=(.30,.27),G=(.38,.26),BP=(.48,.23),RP=(.30,.27))),(5500,dict(T=(.35,.23),g=(.65,.14),r=(.45,.22),i=(.36,.24),G=(.45,.22),BP=(.56,.18),RP=(.35,.24))),(4900,dict(T=(.40,.20),g=(.74,.07),r=(.54,.17),i=(.42,.20),G=(.52,.18),BP=(.66,.11),RP=(.40,.21))),(4300,dict(T=(.45,.16),g=(.83,.0),r=(.64,.10),i=(.48,.17),G=(.60,.13),BP=(.74,.05),RP=(.45,.18))),(0,dict(T=(.30,.28),g=(.55,.25),r=(.50,.25),i=(.33,.28),G=(.40,.27),BP=(.52,.25),RP=(.30,.29)))]
    for t,v in g:
        if T>=t: return v
def flux(x,P,b,a,k,u,exp,ss):
    pm=batman.TransitParams(); pm.ecc=0;pm.w=90;pm.limb_dark='quadratic';pm.t0=0;pm.per=P;pm.rp=k;pm.a=a;pm.inc=np.degrees(np.arccos(min(b/a,0.99999)));pm.u=list(u); return batman.TransitModel(pm,np.asarray(x,float),supersample_factor=ss,exp_time=exp,max_err=1.0,nthreads=1).light_curve(pm)-1
def wls(m,y,w):
    A_=np.vstack([m,np.ones(len(m))]).T; C=np.linalg.inv((A_*w[:,None]).T@A_); c=C@((A_*w[:,None]).T@y); return c[0],np.sqrt(C[0,0])
def comb(L):
    L=[z for z in L if np.isfinite(z[0]) and np.isfinite(z[1]) and z[1]>0]
    if not L: return np.nan,np.nan
    w=np.array([1/z[1]**2 for z in L]); v=np.array([z[0] for z in L]); return (v*w).sum()/w.sum(),1/np.sqrt(w.sum())
def phasecurve(tic,ra,dec,P,t0,dur,secs_):
    knot=max(1.6*P,1.5); blocks=[]
    for s in secs_:
        b=phot(N+f'cut/{tic}_s{s:04d}.fits',ra,dec,P,t0,dur); t=b['t']; f=b['raw']/np.median(b['raw']); g=np.where(np.diff(t)>0.6)[0]; ed=np.r_[0,g+1,len(t)]
        for a,z in zip(ed[:-1],ed[1:]):
            if z-a<100: continue
            tt=t[a:z]; ff=f[a:z]; L=tt[-1]-tt[0]; n=max(1,int(round(L/knot))); kn=np.r_[[tt[0]]*3,np.linspace(tt[0],tt[-1]+1e-6,n+1),[tt[-1]+1e-6]*3]; nb=len(kn)-4; B=np.array([BSpline(kn,np.eye(nb)[i],3)(tt) for i in range(nb)]).T; blocks.append((tt,ff,B,s))
    nh=5; tot=sum(b[2].shape[1] for b in blocks); AtA=np.zeros((tot+nh,tot+nh)); Atb=np.zeros(tot+nh); co=None
    for it in range(4):
        AtA[:]=0;Atb[:]=0;o=0
        for i,(tt,ff,B,s) in enumerate(blocks):
            x=ph(tt,P,t0); p1=2*np.pi*x/P; tr=np.abs(x)<0.62*dur; se=np.abs(ph(tt,P,t0+P/2))<0.5*dur; H=np.vstack([np.cos(p1),np.sin(p1),np.cos(2*p1),np.sin(2*p1),-se.astype(float)]).T; A=np.hstack([B,H]); nb=B.shape[1]
            if co is None: c0=np.linalg.lstsq(B[~tr],ff[~tr],rcond=None)[0]; r=ff-B@c0
            else: r=ff-B@co[o:o+nb]-H@co[tot:]
            sg=1.4826*np.median(np.abs(r[~tr]-np.median(r[~tr]))); m=~tr&(np.abs(r)<4*sg); nbn=max(1,int(round(0.0833/np.median(np.diff(tt))))); rr=r[m]; k=len(rr)//nbn*nbn; be=rr[:k].reshape(-1,nbn).mean(1).std()*np.sqrt(nbn); w=1/max(sg,be)**2; idx=np.r_[np.arange(o,o+nb),np.arange(tot,tot+nh)]; Aw=A[m]; AtA[np.ix_(idx,idx)]+=w*Aw.T@Aw; Atb[idx]+=w*Aw.T@ff[m]; o+=nb
        co=np.linalg.solve(AtA+1e-9*np.eye(len(AtA)),Atb)
    C=np.linalg.inv(AtA+1e-9*np.eye(len(AtA))); a=co[tot:]; e=np.sqrt(np.diag(C)[tot:]); return dict(cos1=(a[0],e[0]),sin1=(a[1],e[1]),cos2=(a[2],e[2]),sin2=(a[3],e[3]),sec=(a[4],e[4]))
def battery(rd):
    r=pd.Series(rd); f=r; tic=int(r.tic); o=dict(tic=tic); D=[]; S={}
    for fn in sorted(glob.glob(N+f'cut/{tic}_s*.fits')):
        s=int(re.search(r'_s(\d+)',fn).group(1))
        try: b=phot(fn,r.ra,r.dec,r.P,r.t0,r.dur)
        except Exception: continue
        if b is None or len(b['t'])<200 or b['s']>0.12: continue
        S[s]=b
    if not S: return None
    t=np.concatenate([S[s]['t'] for s in S]); y=np.concatenate([S[s]['y'] for s in S]); w=np.concatenate([np.full(len(S[s]['t']),1/S[s]['s']**2) for s in S]); e=ephem(t,y,w,r.P,r.dur,dP=0.0005*max(1,r.P),over=8); P,t0,dur=e['P'],e['t0'],e['dur']; o.update(bsnr=e['snr'],bnsec=len(S)); teff=f.teff if np.isfinite(f.teff) else 5000.0; U=LD(teff); win=min(0.32*P,max(1.7*dur,0.09))
    for s in S: b=S[s]; tt,yy=b['t'],b['y']; cad=b['cad']; sg=1.4826*np.median(np.abs(yy-np.median(yy))); D.append((tt,yy,np.full(len(tt),1/sg**2),cad,5 if cad<0.01 else 11,s))
    rho_g=f.mfl/f.rfl**3*1.41 if np.isfinite(f.mfl) and np.isfinite(f.rfl) else np.nan
    def m2(p):
        dP,dT,b,la,k=p; a=np.exp(la) if la<10 else 1e4
        if not(0<=b<1.7 and 0.01<k<0.7 and 1.2<a<60) or b>1+k or b>=a: return 1e12
        c=0
        for tt,yy,ww,ex,ss,s in D: x=ph(tt,P+dP*1e-5,t0+dT*1e-3); q=np.abs(x)<win; c+=np.sum(ww[q]*(yy[q]-flux(x[q],P,b,a,k,U['T'],ex,ss))**2)
        return c
    a0=np.log(((rho_g if np.isfinite(rho_g) else 1.8)*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3)); k0=np.sqrt(max(r.depth,0.002)); best=None
    for b0,k1 in ((0.15,k0*0.93),(0.7,k0*1.02),(1.0,min(0.4,k0*1.8))):
        z=minimize(m2,[0,0,b0,a0,k1],method='Nelder-Mead',options=dict(maxiter=700,xatol=2e-4,fatol=0.05,adaptive=True))
        if best is None or z.fun<best.fun: best=z
    dP,dT,b,la,k=best.x; Pr,tr=P,t0; a=np.exp(la); o.update(P=Pr+dP*1e-5,t0=tr+dT*1e-3,b=b,aR=a,k=k,rho=3*np.pi*a**3/(6.674e-8*(P*86400)**2),rho_gaia=rho_g,chi2=best.fun)
    if np.isfinite(rho_g):
        z=min((minimize(lambda q:m2([q[0],q[1],q[2],np.log((np.clip(np.exp(q[4]),.45,2.2)*rho_g*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3)),q[3]])+(q[4]/0.25)**2+(0 if q[3]<0.25 else 1e6*(q[3]-.25)),[0,0,b0,k0,0],method='Nelder-Mead',options=dict(maxiter=500,xatol=2e-4,fatol=0.05,adaptive=True)) for b0 in (0.2,0.75)),key=lambda z:z.fun); o.update(dchi2_planet=z.fun-best.fun,b_p=z.x[2],k_p=z.x[3])
    if o.get('dchi2_planet',99)<6 and np.isfinite(rho_g): q=z.x; P+=q[0]*1e-5; t0+=q[1]*1e-3; b,k=q[2],q[3]; a=(np.clip(np.exp(q[4]),.45,2.2)*rho_g*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3); o['template']='planet'; o['P'],o['t0']=P,t0
    else: o['template']='free'; P=Pr+dP*1e-5; t0=tr+dT*1e-3
    d0=-flux(np.array([0.0]),P,b,a,k,U['T'],1e-4,1)[0]; o['depth0']=d0
    def sc(tt,yy,ww,ex,ss,u,sel=None,off=0):
        x=ph(tt,P,t0+off); q=np.abs(x)<win
        if sel is not None: q&=sel
        if q.sum()<8: return np.nan,np.nan
        m=flux(x[q],P,b,a,k,u,ex,ss)
        if (m<-0.2*d0).sum()<2: return np.nan,np.nan
        return wls(m,yy[q],ww[q])
    odd=[];ev=[];se=[]
    for tt,yy,ww,ex,ss,s in D: n=np.round((tt-t0)/P).astype(int); odd.append(sc(tt,yy,ww,ex,ss,U['T'],n%2==1)); ev.append(sc(tt,yy,ww,ex,ss,U['T'],n%2==0)); se.append(sc(tt,yy,ww,ex,ss,U['T'],None,P/2))
    (o['odd'],o['eodd']),(o['even'],o['eeven']),(o['sec'],o['esec'])=comb(odd),comb(ev),comb(se)
    zt=ztf(tic,r.ra,r.dec)
    for fid,bn in ((1,'g'),(2,'r'),(3,'i')):
        q=series(zt,fid) if zt is not None else None
        if q is None: continue
        X,Y,E=q; x=ph(X,P,t0); oo=np.abs(x)>0.6*dur; s=np.std(Y[oo])
        try: o['z'+bn],o['ez'+bn]=sc(X,Y,np.full(len(X),1/s**2),30/86400,1,U[bn])
        except Exception: pass
    g=epochs(f.dr4) if pd.notna(f.dr4) else None
    if g is not None:
        gsh=0.0
        for bn,u in (('g','G'),('bp','BP'),('rp','RP')):
            Y=g[bn+'_flux'].values.astype(float); X=g.btjd.values if bn=='g' else g[bn+'_obs_time'].values.astype(float)+2455197.5-2457000-19.5/86400; er=g[bn+'_flux_error'].values.astype(float); q=np.isfinite(Y)&np.isfinite(X); Y=Y[q];X=X[q];er=er[q]
            if len(Y)<8: continue
            er=er/np.median(Y); Y=Y/np.median(Y)-1; x=ph(X,P,t0); oo=np.abs(x)>0.6*dur; s=1.4826*np.median(np.abs(Y[oo]-np.median(Y[oo]))); Y=Y-np.median(Y[oo])
            def one(sh):
                m0=flux(ph(X,P,t0+sh),P,b,a,k,U[u],45/86400,1); q=np.isfinite(er)&(np.abs(Y)<0.25); q&=~((Y>4*s)|(Y<1.8*m0-4*s)&(m0<0)|(Y<-4*s)&(m0>-1e-9)); m=m0[q]; W=1/np.maximum(er[q],s)**2; den=(W*m*m).sum()
                if den<=0: return 1e9,np.nan,np.nan,0
                A1=(W*m*Y[q]).sum()/den; return (W*(Y[q]-A1*m)**2).sum()+(sh/0.0015)**2,A1,1/np.sqrt(den),int((m<-0.3*d0).sum())
            if bn=='g': gsh=min(np.linspace(-0.004,0.004,17),key=lambda v:one(v)[0])
            c2_,A1,eA,nn=one(gsh); o['G'+bn]=A1; o['eG'+bn]=eA; o['G'+bn+'_n']=nn; o['s'+bn]=s
            if bn=='g': o['g_outdips']=int((-Y[oo]>max(0.5*d0,4.5*s)).sum())
    try:
        pc=phasecurve(tic,r.ra,r.dec,P,t0,max(dur,0.05),sorted(S))
        for n in ('cos1','sin1','cos2','sin2','sec'): o['pc_'+n],o['epc_'+n]=pc[n]
        M=f.mfl if np.isfinite(f.mfl) else 0.8; ar=(rho_g*(P*86400)**2*6.674e-8/(3*np.pi))**(1/3) if np.isfinite(rho_g) else a; amp=1.38*ar**-3; o['m_tide']=-pc['cos2'][0]/amp*M*1047.6; o['em_tide']=pc['cos2'][1]/amp*M*1047.6
    except Exception as ex: o['pcerr']=repr(ex)[:80]
    o['Rp']=k*f.rfl*9.731 if np.isfinite(f.rfl) else np.nan; o['Rp_p']=o.get('k_p',np.nan)*f.rfl*9.731; return o
def judge(g):
    f=g; o={}; q=lambda n: g.get(n,np.nan) if g.get(n,np.nan) is not None else np.nan; A={b:(q(n),q('e'+n)) for b,n in (('g','zg'),('r','zr'),('i','zi'),('G','Gg'),('RP','Grp'))}; ok={b:v for b,v in A.items() if np.isfinite(v[0]) and np.isfinite(v[1]) and 0<v[1]<2}; main={b:v for b,v in ok.items() if b in('g','r','i','G')}; o['onstar']=np.sqrt(sum(max(0,v[0]/v[1])**2 for v in main.values())) if main else 0.; m=np.nan; o['chi']=0.; o['ndf']=0; o['br']=0.
    if main:
        w=np.array([1/(v[1]**2+(0.12*max(v[0],.1))**2) for v in main.values()]); x=np.array([v[0] for v in main.values()]); m=(w*x).sum()/w.sum(); o['chi']=((x-m)**2*w).sum(); o['ndf']=len(x)-1; red=[v for b,v in ok.items() if b in('i','RP','r')]
        if 'g' in main and red: ww=np.array([1/v[1]**2 for v in red]); mr=(ww*np.array([v[0] for v in red])).sum()/ww.sum(); o['br']=(main['g'][0]-mr)/np.hypot(main['g'][1],1/np.sqrt(ww.sum()))
    o['oe']=abs(q('odd')-q('even'))/np.hypot(q('eodd'),q('eeven')); o['secs_']=q('sec')/q('esec'); k=q('k_p') if np.isfinite(q('k_p')) else np.sqrt(q('depth0')/1.2); o['rel']=m; o['Rpj']=k*np.sqrt(max(1,m) if np.isfinite(m) else 1)*f['rfl']*9.731; mt=q('m_tide'); emt=1.3*q('em_tide'); bad=[]
    if f['ruwe']>1.6 or pd.notna(f['nss']) or pd.notna(f['efreq']) or pd.isna(f['plx']): bad.append('1 Gaia: binary/poor single-star fit')
    if q('dchi2_planet')>10: bad.append('3 shape')
    if o['Rpj']>2 or not np.isfinite(o['Rpj']): bad.append('4 >2 RJ')
    if (o['ndf']>0 and o['chi']>[0,6.63,9.21,11.34][min(3,o['ndf'])]) or abs(o['br'])>2.6: bad.append('5 colour')
    if o['oe']>3.5: bad.append('6 odd/even')
    if o['secs_']>3.5 and q('sec')>.08: bad.append('7 second eclipse')
    if np.isfinite(mt) and mt/emt>3 and mt>150 and f['P']<3: bad.append('8 tides: star')
    if o['onstar']<5: bad.append('2 on-star not proven (%.1f)'%o['onstar'])
    o['bad']='; '.join(bad); return o
def safeC(r):
    try: b=battery(r)
    except Exception as e: return dict(tic=r['tic'],err=repr(e)[:200])
    if b is None: return dict(tic=r['tic'],err='no usable images')
    return b
def stageC(name,ex):
    t=time.time(); b=pd.read_csv(N+f'B_{name}.csv'); b=b[b.okB==True].drop_duplicates('gaia') if 'okB' in b else b.iloc[:0]
    if not len(b): pd.DataFrame().to_csv(N+f'C_{name}.csv',index=False); say(name,'nothing to test'); return
    os.makedirs(N+'ztf',exist_ok=True); n=fetch_gaia(b.dr4); G=[onstar(r) for r in b.to_dict('records')]; b=b.reset_index(drop=True); b=pd.concat([b,pd.DataFrame(G)],axis=1); say(name,len(b),'stars; Gaia histories asked/got',n,b.gclass.value_counts().to_dict(),f'| {time.time()-t:.0f} s'); keep=b[b.gclass.isin(['on-star','undecided'])]
    with cf.ThreadPoolExecutor(5) as tx: z=list(tx.map(lambda r:ztf(int(r['tic']),r['ra'],r['dec']) is not None,keep.to_dict('records')))
    say(name,'ZTF for',sum(z),'of',len(z),f'| {time.time()-t:.0f} s'); R=[]
    for r,o in zip(keep.to_dict('records'),ex.map(safeC,keep.to_dict('records'))):
        q={**r,**o}
        if 'err' not in o: q.update(judge(q))
        R.append(q)
    c=pd.DataFrame(R); rest=b[~b.gclass.isin(['on-star','undecided'])].copy(); rest['bad']='0 '+rest.gclass; c=pd.concat([c,rest],ignore_index=True); c.to_csv(N+f'C_{name}.csv',index=False); p=c[c.bad.fillna('x')=='']; q=c[c.bad.astype(str).str.match(r'^2 on-star not proven \([^)]*\)$')]; say(name,'battery done:',len(R),'| pass every rule:',len(p),list(p.tic.astype(int)),'| only on-star unproven:',list(q.tic.astype(int)),f'| {time.time()-t:.0f} s'); return c
if __name__=='__main__':
    os.nice(5); want=['s%04d-cam%d'%tuple(map(int,x.split('-'))) for x in sys.argv[1:]]
    with cf.ProcessPoolExecutor(10) as ex:
        while want:
            for w in list(want):
                if os.path.exists(N+f'B_{w}.csv') and time.time()-os.path.getmtime(N+f'B_{w}.csv')>5:
                    try: stageC(w,ex)
                    except Exception as e: say(w,'FAILED',repr(e)[:400])
                    want.remove(w)
            if want: time.sleep(30)
    say('STAGE C DONE')
