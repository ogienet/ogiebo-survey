
"""Second checks for stars whose dip repeats in the light curves of other sectors: (1) Gaia DR4's view of the star, (2) TESS images of up to 7 sectors, one joint ephemeris. Rules as in the first survey (pre, stageA2, flagA2)."""
from vet import *
from astropy.wcs import WCS
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
def tap(q,t=300,tries=8):
    d=urllib.parse.urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q}).encode(); err=''
    for k in range(tries):
        try: return pd.read_csv(io.BytesIO(urllib.request.urlopen(TAP,d,timeout=t).read()))
        except urllib.error.HTTPError as e:
            b=e.read().decode(errors='replace')
            if e.code in (400,404): raise RuntimeError(b[:800])
            err=f'{e.code} {b[:200]}'
        except Exception as e: err=repr(e)[:200]
        time.sleep(5+8*k)
    raise RuntimeError('gave up: '+err)
def gaia(dr3):
    dr3=[int(x) for x in dr3]; M=[];G=[];X=[];E=[];T=[]
    for i in range(0,len(dr3),150):
        m=tap(f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(map(str,dr3[i:i+150]))})"); m['ok']=m.probable_match.astype(str).str.lower().isin(['true','t','1']); m=m.sort_values(['dr3_source_id','ok','angular_distance'],ascending=[True,False,True]).drop_duplicates('dr3_source_id'); M.append(m[['dr3_source_id','source_id']]); ids=','.join(str(int(x)) for x in m.source_id)
        G.append(tap(f"SELECT g.source_id AS dr4,g.phot_g_mean_mag AS gm,g.bp_rp AS bprp4,g.parallax AS plx,g.parallax_error AS eplx,g.pmra,g.pmdec,g.ruwe,g.ipd_frac_multi_peak AS mpk,g.ipd_gof_harmonic_amplitude AS ipd,g.radial_velocity AS rv,g.radial_velocity_error AS erv,g.rv_nb_transits AS nrv,g.phot_variable_best_class AS vcl,x.teff_gspphot AS teff,x.logg_gspphot AS logg,x.radius_flame AS rfl,x.radius_gspphot AS rgp,x.mass_flame AS mfl,x.mass_gspphot AS mgp,x.mh_gspphot AS mh,x.ag_gspphot AS ag FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.ap_xp AS x ON g.source_id=x.source_id WHERE g.source_id IN ({ids})"))
        X.append(tap(f"SELECT source_id AS dr4,solution_type AS nss,period AS pnss FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})")); E.append(tap(f"SELECT source_id AS dr4, frequency AS efreq FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({ids})")); T.append(tap(f"SELECT source_id AS dr4, transit_period AS gtrp FROM gaiadr4.vari_planetary_transit WHERE source_id IN ({ids})"))
    c=lambda L: pd.concat([x for x in L],ignore_index=True).drop_duplicates('dr4'); m=pd.concat(M,ignore_index=True).rename(columns={'dr3_source_id':'gaia','source_id':'dr4'}); return m.merge(c(G),on='dr4',how='left').merge(c(X),on='dr4',how='left').merge(c(E),on='dr4',how='left').merge(c(T),on='dr4',how='left')
def cheap(f):
    R=f.rfl; rp=np.sqrt(f.depth/1.15)*R*9.731
    if f.ruwe>1.6 or pd.notna(f.nss) or pd.notna(f.efreq) or pd.isna(f.plx): return 'Gaia: binary or poor single-star fit'
    if (not np.isfinite(R)) or R>2.6: return 'giant or no radius'
    return 'bigger than 2.3 Jupiters' if rp>2.3 else ''
# ---------- TESS images ----------
def secs(ra,dec):
    for k in range(5):
        try: return sorted(set(int(x['sector']) for x in json.loads(urllib.request.urlopen(f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={dec}&radius=0',timeout=90).read())['results']))
        except Exception: time.sleep(3+3*k)
    return []
def choose(S,s0,n=7):
    if len(S)<=n: return S
    keep=[s0] if s0 in S else []; mid=[s for s in S if 27<=s<=55]; late=[s for s in S if s>55]; pick=lambda L,m: [L[int(round(i))] for i in np.linspace(0,len(L)-1,min(m,len(L)))] if L else []
    keep+=pick(late,3); keep+=pick(mid,n-len(set(keep))); rest=[s for s in S if s not in keep]; keep+=pick(rest,max(0,n-len(set(keep)))); return sorted(set(keep))
def slim(tic,ra,dec,s):
    out=N+f'cut/{tic}_s{s:04d}.fits'
    if os.path.exists(out): return out
    for k in range(4):
        try:
            b=urllib.request.urlopen(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&y=15&x=15&units=px&sector={s}',timeout=250).read(); z=zipfile.ZipFile(io.BytesIO(b)); n=[x for x in z.namelist() if x.endswith('.fits')][0]
            h=fits.open(io.BytesIO(z.read(n))); d=h[1].data; t=np.array(d['TIME'],float); F=np.array(d['FLUX'],np.float32); q=np.array(d['QUALITY']); g=(q==0)&np.isfinite(t)&(np.nansum(F,axis=(1,2))!=0); t=t[g];F=F[g]
            if len(t)<150: return None
            cad=np.median(np.diff(t)); m=max(1,int(round(1/144/cad))) if cad<0.004 else 1
            if m>1:
                k2=len(t)//m*m; T2=t[:k2].reshape(-1,m); F2=F[:k2].reshape(-1,m,F.shape[1],F.shape[2]); ok=(T2[:,-1]-T2[:,0])<cad*(m+0.5); t=T2.mean(1)[ok]; F=F2.mean(1)[ok]
            c=fits.BinTableHDU.from_columns([fits.Column('TIME','D',array=t),fits.Column('FLUX',f'{F.shape[1]*F.shape[2]}E',dim=f'({F.shape[2]},{F.shape[1]})',array=F),fits.Column('QUALITY','J',array=np.zeros(len(t),int))]); fits.HDUList([fits.PrimaryHDU(),c,h[2].copy()]).writeto(out+'.tmp',overwrite=True); os.replace(out+'.tmp',out); return out
        except Exception: time.sleep(3+4*k)
    return None
def phot(fn,ra,dec,P,t0,dur,win=1.0):
    from wotan import flatten
    with fits.open(fn) as h: d=h[1].data; F=np.array(d['FLUX'],float); t=np.array(d['TIME'],float); q=np.array(d['QUALITY']); w=WCS(h[2].header)
    x,y=w.all_world2pix(ra,dec,0); x=float(x);y=float(y); g=(q==0)&np.isfinite(t)&(np.nansum(F,axis=(1,2))!=0); F=F[g];t=t[g]; ny,nx=F.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; r=np.hypot(xx-x,yy-y); med=np.nanmedian(F,0); ann=(r>4.0)&(r<7.5); lim=np.percentile(med[ann],45); bg=ann&(med<=lim); B=np.nanmedian(F[:,bg],axis=1); best=None; intr=np.abs(ph(t,P,t0))<0.6*dur; cad=np.median(np.diff(t)); k=~intr
    for rad in (0.75,1.05,1.5,1.9,2.3):
        ap=r<rad
        if ap.sum()<1: continue
        f=np.nansum(F[:,ap]-B[:,None],axis=1); m=np.nanmedian(f)
        if m<=0: continue
        ff=f/m; ft=ff.copy(); ft[intr]=np.interp(t[intr],t[k],ff[k]); fl,tr=flatten(t,ft,method='biweight',window_length=win,break_tolerance=0.5,edge_cutoff=0.0,cval=5.0,return_trend=True); y_=ff/tr-1; ok=np.isfinite(y_); o=ok&~intr; s=1.4826*np.nanmedian(np.abs(y_[o]-np.nanmedian(y_[o]))); sc=s*np.sqrt(cad*24)
        if best is None or sc<best['sc']: best=dict(sc=sc,rad=rad,t=t[ok],y=y_[ok]-np.nanmedian(y_[o]),s=s,npix=int(ap.sum()),med=m,cad=cad,raw=f[ok],bk=B[ok],x=x,y0=y)
    if best is None: return None
    k=(best['y']<4.5*best['s'])&(best['y']>-6*best['s']-0.06)
    for z in ('t','y','raw','bk'): best[z]=best[z][k]
    return best
def imtest(r):
    S=secs(r['ra'],r['dec']); s0=int(r['src'][1:5]); use=choose(S,s0)
    with cf.ThreadPoolExecutor(3) as ex: fl=list(zip(use,ex.map(lambda s:slim(int(r['tic']),r['ra'],r['dec'],s),use)))
    D={}
    for s,f in fl:
        if f is None: continue
        try: b=phot(f,r['ra'],r['dec'],r['P'],r['t0'],max(r['dur'],0.05) if s==s0 else 1e-6)
        except Exception: continue
        if b is None or len(b['t'])<150 or b['s']>0.12: continue
        D[s]=b
    if not D: return None
    def cat():
        t=np.concatenate([D[s]['t'] for s in D]); o=np.argsort(t,kind='stable'); return t[o],np.concatenate([D[s]['y'] for s in D])[o],np.concatenate([np.full(len(D[s]['t']),1/D[s]['s']**2) for s in D])[o],np.concatenate([np.full(len(D[s]['t']),s) for s in D])[o]
    t,y,w,sec=cat(); e=ephem(t,y,w,r['P'],r['dur'],dP=0.0045*max(1,r['P']/1.5) if r['nsec']<2 else 0.0008*max(1,r['P']),over=6)
    for s,f in fl:
        if s in D:
            try:
                b=phot(f,r['ra'],r['dec'],e['P'],e['t0'],max(e['dur'],0.05))
                if b is not None: D[s]=b
            except Exception: pass
    t,y,w,sec=cat(); e=ephem(t,y,w,e['P'],e['dur'],dP=0.00025*max(1,r['P']),over=8); P,t0,du=e['P'],e['t0'],e['dur']; o={k:r[k] for k in ('tic','gaia','known','ra','dec','T','G','bprp','src','P1','snr1','ntwin')}; o.update(e); o['depth'],o['edepth'],_=box(t,y,w,P,t0,du); common(o,t,y,w,sec,P,t0,du,(0.45,2.5)); o['tglc_depth']=r['depth']; o['nall']=len(S); return o
def flagB(a):
    return (a.snr>10)&(a.nsec_bad==0)&((a.oe_sig<6)|(abs(a.odd-a.even)<0.15*a.depth))&((a.sec05<4*a.esec)|(a.sec05<0.1*a.depth))&(a.depth>0.002)&(a.depth<0.05)&((abs(a.c2)<0.06*a.depth)|(abs(a.c2)<3*a.ec2))&(a.dur*24<4)&(a.nsec_ok>=2)
def safe(r):
    try: return imtest(r)
    except Exception as e: return dict(tic=r['tic'],err=repr(e)[:150])
def stageB(name,ex):
    t=time.time(); a=pd.read_csv(N+f'A_{name}.csv'); a=a[a.okA].drop_duplicates('gaia'); KP=pd.read_csv(N+'known_periods.csv'); J=set(map(int,open(N+'judged_before.txt').read().split())); n0=len(a); a['listed']=''
    for i,r in a.iterrows():
        q=KP[KP.tic==r.tic]; x=q.per/r.P; h=q[np.min([np.abs(x/z-1) for z in (.5,1,2)],axis=0)<0.004] if len(q) else q
        if len(h): a.loc[i,'listed']=str(h.name.iloc[0])+' '+str(h.kind.iloc[0])
    new=a[(a.listed=='')&~a.tic.isin(J)].copy(); g=gaia(new.gaia) if len(new) else pd.DataFrame(); f=new.merge(g,on='gaia',how='left'); f['why']=[cheap(r) for r in f.itertuples()] if len(f) else []; f.to_csv(N+f'G_{name}.csv',index=False); a[a.listed!=''].to_csv(N+f'K_{name}.csv',index=False)
    keep=f[f.why=='']; say(name,n0,'dips pass |',(a.listed!='').sum(),'already listed |',int(a.tic.isin(J).sum()),'judged in earlier searches |',len(new),'new |',f.why.value_counts().to_dict(),'| to the images:',len(keep)); R=[]
    for o in ex.map(safe,keep.to_dict('records')):
        if o is None: continue
        R.append(o)
    b=pd.DataFrame(R)
    if len(b) and 'snr' in b: b=b.merge(f[['gaia']+[c for c in g.columns if c!='gaia']],on='gaia',how='left'); b['okB']=flagB(b)
    b.to_csv(N+f'B_{name}.csv',index=False); say(name,'images checked:',len(b),'| pass:',int(b.okB.sum()) if 'okB' in b else 0,f'| {time.time()-t:.0f} s'); return b
if __name__=='__main__':
    os.nice(5); os.makedirs(N+'cut',exist_ok=True); want=['s%04d-cam%d'%tuple(map(int,x.split('-'))) for x in sys.argv[1:]]
    with cf.ProcessPoolExecutor(8) as ex:
        while want:
            for w in list(want):
                if os.path.exists(N+f'A_{w}.csv') and time.time()-os.path.getmtime(N+f'A_{w}.csv')>5:
                    try: stageB(w,ex)
                    except Exception as e: say(w,'FAILED',repr(e)[:400])
                    want.remove(w)
            if want: time.sleep(30)
    say('STAGE B DONE')
