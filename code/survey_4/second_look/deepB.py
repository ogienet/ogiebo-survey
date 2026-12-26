"""Second look, stage B: signals that pass the gentler light-curve test -> earlier reports -> Gaia DR4 size and binary cuts -> Gaia brightness histories -> TESS images of up to 7 sectors -> the survey's test battery.
Same programs as the first look (vet2, vet3); differences: measured red noise scales the errors, and one weak sector in six is allowed."""
import sys,os,time,glob,json,concurrent.futures.process; sys.path.insert(0,'/home/claude/deep/w'); sys.path.insert(1,'/home/claude/gbulk')
import vet3; from vet3 import *
D='/home/claude/deep/'
_z=vet3.ztf
def cached(t,ra,dec): return _z(t,ra,dec) if os.path.exists(N+f'ztf/{int(t)}.csv') else None
vet3.ztf=cached
def dead():
    X=set(); q='/home/claude/'
    for f in glob.glob(q+'north/work/G_*.csv'): d=pd.read_csv(f); X|=set(d.tic[d.why.notna()].astype(int))
    for f in glob.glob(q+'north/work/C_*.csv'): d=pd.read_csv(f); X|=set(d.tic[d.bad.astype(str).str.contains(r'(?:^|; )(?:0 |3 |4 |5 |7 |8 )')].astype(int))
    for w in ('east','belt'):
        d=pd.read_csv(q+w+'/work/gclass.csv'); X|=set(d.tic[d.gclass.isin(['off-star','stellar eclipse','variable'])].astype(int)); d=pd.read_csv(q+w+'/work/judgedB.csv'); X|=set(d.tic[d.bad.astype(str).str.contains(r'(?:^|; )(?:1 |3 |4 |5 |7 |8 |8b )')].astype(int))
    return X
def listed(a):
    m=pd.read_csv('/home/claude/known_marion/master.csv.gz',low_memory=False,usecols=['tic','name','period_d','kind']); m=m[m.kind!='raw']; e=pd.read_parquet('/home/claude/known_marion/eb_lists.parquet',columns=['tic','name','period_d','kind']); k=pd.read_csv(N+'known_periods.csv').rename(columns={'per':'period_d'}); K=pd.concat([m,e,k],ignore_index=True).dropna(subset=['tic','period_d']); K['tic']=K.tic.astype('int64'); K=K[K.tic.isin(set(a.tic))]; G={t:g for t,g in K.groupby('tic')}; o=[]
    for r in a.itertuples():
        g=G.get(int(r.tic)); s=''
        if g is not None:
            x=g.period_d.values/r.P; h=np.min([np.abs(x/z-1) for z in (1/3,.5,1,2,3)],axis=0)<0.004
            if h.any(): q=g[h].sort_values('kind',key=lambda v:v.map({'planet':0,'CP':0,'KP':0,'candidate':1,'PC':1,'CTOI':1}).fillna(2)).iloc[0]; s=f'{q.kind}|{q["name"]}'
        o.append(s)
    return o
def measure(o,t,y,w,s,P,t0,du):
    d,ed,_=box(t,y,w,P,t0,du); o['depth'],o['edepth']=d,ed; us=sorted(set(s)); ds=[box(t[s==k],y[s==k],w[s==k],P,t0,du) for k in us]
    f=np.linspace(0,1,82)[1:-1]; f=f[(np.abs(f)>1.2*du/P)&(np.abs(f-1)>1.2*du/P)&(np.abs(f-.5)>1.2*du/P)]; z=np.array([box(t,y,w,P,t0+a*P,du)[:2] for a in f]); z=z[np.isfinite(z[:,0])]; beta=max(1.0,1.4826*np.median(np.abs(z[:,0]-np.median(z[:,0])))/np.median(z[:,1])) if len(z)>20 else 1.0
    o['beta']=beta; o['snr_red']=d/(ed*beta); o['rival']=np.nanmax(z[:,0])/d if len(z) else np.nan; common(o,t,y,w,s,P,t0,du,(0.45,2.5*min(beta,2)))
def imtest2(r):
    S=secs(r['ra'],r['dec']); s0=int(r['src'][1:5]); use=choose(S,s0)
    with cf.ThreadPoolExecutor(3) as ex: fl=list(zip(use,ex.map(lambda s:slim(int(r['tic']),r['ra'],r['dec'],s),use)))
    Q={}
    for s,f in fl:
        if f is None: continue
        try: b=phot(f,r['ra'],r['dec'],r['P'],r['t0'],max(r['dur'],0.05) if s==s0 else 1e-6)
        except Exception: continue
        if b is None or len(b['t'])<150 or b['s']>0.12: continue
        Q[s]=b
    if not Q: return None
    def cat():
        t=np.concatenate([Q[s]['t'] for s in Q]); o=np.argsort(t,kind='stable'); return t[o],np.concatenate([Q[s]['y'] for s in Q])[o],np.concatenate([np.full(len(Q[s]['t']),1/Q[s]['s']**2) for s in Q])[o],np.concatenate([np.full(len(Q[s]['t']),s) for s in Q])[o]
    t,y,w,sec=cat(); e=ephem(t,y,w,r['P'],r['dur'],dP=0.0045*max(1,r['P']/1.5) if r['nsec']<2 else 0.0008*max(1,r['P']),over=6)
    for s,f in fl:
        if s in Q:
            try:
                b=phot(f,r['ra'],r['dec'],e['P'],e['t0'],max(e['dur'],0.05))
                if b is not None: Q[s]=b
            except Exception: pass
    t,y,w,sec=cat(); e=ephem(t,y,w,e['P'],e['dur'],dP=0.00025*max(1,r['P']),over=8); o={k:r.get(k) for k in ('tic','gaia','known','ra','dec','T','G','bprp','src','P1','snr1','mult')}; o.update(e); measure(o,t,y,w,sec,e['P'],e['t0'],e['dur']); o['tglc_depth']=r['depth']; o['nall']=len(S); return o
def flagB2(a):
    return (a.snr>10)&(a.snr_red>7)&(a.nsec_bad<=np.floor(0.17*a.nsec))&((a.oe_sig/a.beta<4)|(abs(a.odd-a.even)<0.15*a.depth))&((a.sec05<4*a.esec*a.beta)|(a.sec05<0.1*a.depth))&(a.depth>0.002)&(a.depth<0.05)&((abs(a.c2)<0.06*a.depth)|(abs(a.c2)<3*a.ec2*a.beta))&(a.dur*24<4)&(a.nsec_ok>=2)&(a.rival<0.6)
def judge2(q):
    g=dict(q); 
    for k in ('eodd','eeven','esec'): g[k]=g.get(k,np.nan)*g.get('beta',1.0)
    return judge(g)
def alive(q):
    if isinstance(q.get('err'),str): return False
    k=q['k_p'] if np.isfinite(q.get('k_p',np.nan)) else np.sqrt(q['depth0']/1.2)
    return not (re.search(r'(^|; )[13678] ',q['bad']) or k*q['rfl']*9.731>2 or not np.isfinite(q['rfl']))
def star(r):
    """one star: images, then the battery if they agree; its image files are removed again unless it is still in the running"""
    q=dict(r); ok=False
    try:
        o=imtest2(r)
        if o is None: q['stage']='no images'
        else:
            q.update(o); f=flagB2(pd.DataFrame([o])).iloc[0]; q['okB']=bool(f); q['stage']='images'
            if f:
                b=safeC(q); q.update(b); q['stage']='battery'
                if 'err' not in b: q.update(judge2(q)); ok=alive(q)
    except Exception as e: q['err']=repr(e)[:200]
    q['alive']=ok
    if not ok:
        for f in glob.glob(N+f"cut/{int(r['tic'])}_s*.fits"): os.remove(f)
    return q
def field(name,ex,DEAD,seen):
    t=time.time(); a=pd.read_csv(D+f'A_{name}.csv'); a=a[a.ok].drop_duplicates('gaia'); n0=len(a); a['listed']=listed(a); a[a.listed!=''].to_csv(D+f'K_{name}.csv',index=False); L=(a.listed!='').sum(); a=a[a.listed=='']; x=a.tic.isin(DEAD); n1=int(x.sum()); a=a[~x&~a.tic.isin(seen)].copy(); seen|=set(a.tic)
    fn=D+f'G_{name}.csv'
    if os.path.exists(fn): f=pd.read_csv(fn); f['why']=f.why.fillna('')
    else:
        sys.path.insert(0,'/home/claude/gbulk'); import catg; g=catg.gaia(a.gaia); f=a.merge(g,on='gaia',how='left'); f['why']=[cheap(r) for r in f.itertuples()]; f.to_csv(fn,index=False)
    k=f[f.why==''].copy(); say(name,n0,'pass the light curves |',L,'already listed |',n1,'settled in the first look |',len(f),'new |',f.why.value_counts().to_dict())
    import fetch
    def one(s):
        p=N+f'gaia/{int(s)}.csv'
        if os.path.exists(p): return
        for j in range(3):
            try: d=fetch.grab(int(s)); open(p+'.t','w').write('' if d is None or not len(d) else d.to_csv(index=False)); os.replace(p+'.t',p); return
            except Exception: time.sleep(1+2*j)
    with cf.ThreadPoolExecutor(4) as tx: list(tx.map(one,k.dr4.dropna().astype('int64')))
    k=pd.concat([k.reset_index(drop=True),pd.DataFrame([onstar(r) for r in k.to_dict('records')])],axis=1) if len(k) else k
    go=k[k.gclass.isin(['on-star','undecided'])] if len(k) else k; say(name,'Gaia histories:',k.gclass.value_counts().to_dict() if len(k) else {},'| to the images:',len(go),f'| {time.time()-t:.0f} s'); k[~k.index.isin(go.index)].to_csv(D+f'X_{name}.csv',index=False); R=[]
    part=D+f'B_{name}.part'; have=set()
    if os.path.exists(part): R=[json.loads(l) for l in open(part)]; have={int(q['tic']) for q in R}
    jobs=[r for r in go.to_dict('records') if int(r['tic']) not in have]
    for attempt in range(4):
        if not jobs: break
        try:
            with ex() as pool, open(part,'a') as out:
                fut={pool.submit(star,r):r for r in jobs}
                for u in cf.as_completed(fut):
                    q=u.result(); R.append(q); have.add(int(q['tic'])); out.write(json.dumps(q,default=lambda v:v.item() if hasattr(v,'item') else str(v))+chr(10)); out.flush()
        except cf.process.BrokenProcessPool: say(name,'a worker ran out of memory; going on with the rest')
        jobs=[r for r in jobs if int(r['tic']) not in have]
    b=pd.DataFrame(R); b.to_csv(D+f'B_{name}.csv',index=False); say(name,'images:',len(b),'| agree:',int((b.okB==True).sum()) if 'okB' in b else 0,'| still in the running:',int(b.alive.sum()) if len(b) else 0,list(b.tic[b.alive].astype(int)) if len(b) else [],f'| {time.time()-t:.0f} s')
if __name__=='__main__':
    import multiprocessing as mp
    order=[x.split('/')[-1] for l in open(D+'all.sh') if l.startswith('for f in') for x in l.split(' in ')[1].split(';')[0].split()]; want=sys.argv[1:] or order; DEAD=dead(); seen=set(); say(len(DEAD),'stars settled in the first look')
    for w in want:
        if os.path.exists(D+f'B_{w}.csv'): seen|=set(pd.read_csv(D+f'G_{w}.csv').tic)
    want=[w for w in want if not os.path.exists(D+f'B_{w}.csv')]
    ex=lambda: cf.ProcessPoolExecutor(int(os.environ.get('NW','4')),max_tasks_per_child=10,mp_context=mp.get_context('spawn'))
    if True:
        while want:
            w=want[0]; p=D+f'A_{w}.csv'
            if os.path.exists(p) and time.time()-os.path.getmtime(p)>5:
                try: field(w,ex,DEAD,seen)
                except Exception as e: import traceback; say(w,'FAILED',repr(e)[:300],traceback.format_exc()[-600:])
                want.pop(0)
            else: time.sleep(10)
    say('STAGE B DONE')
