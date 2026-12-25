# Gaia DR4 epoch photometry folded on the TESS ephemeris: is the dip on this exact star?
import sys, concurrent.futures as cf, threading; from vetlib import *
a=pd.read_csv('work/stageA_flag.csv'); a=a[a.okA&(a.nsec_ok>=2)]; fn='work/stageB.csv'; done=set()
if os.path.exists(fn): old=pd.read_csv(fn); done=set(old.gaia)
pm=float(sys.argv[1]) if len(sys.argv)>1 else 1.35; kn=int(sys.argv[2]) if len(sys.argv)>2 else 0; lim=int(sys.argv[3]) if len(sys.argv)>3 else 60
a=a[(a.P<pm)&(~a.gaia.isin(done))&(a.known==kn)].sort_values('P').head(lim); print(len(a),'to check',flush=True)
idm={}
for i in range(0,len(a),100): idm.update(gaia_ids(a.gaia.values[i:i+100]))
def one(r):
    s=idm.get(int(r.gaia)); 
    try: return r,s,gaia_epoch(s) if s else None
    except Exception as e: return r,s,None
R=[]
def analyse(r,s,g):
    o=dict(tic=int(r.tic),gaia=int(r.gaia),dr4=s,known=int(r.known),T=r['T'],bprp=r.bprp,P=r.P,t0=r.t0,dur=r.dur,depth=r.depth)
    for band,fc in (('g','g_flux'),('bp','bp_flux'),('rp','rp_flux')):
        f=g[fc].values.astype(float); tt=g.btjd.values if band=='g' else (g[band+'_obs_time'].values.astype(float)+2455197.5-2457000.0-19.5/86400); er=g[fc+'_error'].values.astype(float); k=np.isfinite(f)&np.isfinite(er)&(er>0)&np.isfinite(tt); f=f[k];tt=tt[k];er=er[k]
        if len(f)<8: continue
        m=np.median(f); f=f/m-1; x=ph(tt,r.P,r.t0); ex=0.0006*np.abs(tt-2300)/365  # rough ephemeris drift allowance (days)
        i=np.abs(x)<0.40*r.dur; oo=np.abs(x)>0.70*r.dur; b=np.median(f[oo]); sc=1.4826*np.median(np.abs(f[oo]-b)); sc=max(sc,np.median(er/m))
        o[band+'_nin']=int(i.sum()); o[band+'_n']=len(f); o[band+'_sc']=sc
        if i.sum(): d=b-f[i]; o[band+'_dep']=np.mean(np.sort(d)); o[band+'_sig']=o[band+'_dep']/(sc/np.sqrt(i.sum())); o[band+'_all']=' '.join(f'{100*v:.2f}' for v in np.sort(d))
        o[band+'_outdip']=int(((b-f[oo])>max(0.5*r.depth,4.5*sc)).sum())
    return o
with cf.ThreadPoolExecutor(10) as ex:
    fut=[ex.submit(one,r) for _,r in a.iterrows()]
    for fu in cf.as_completed(fut):
        r,s,g=fu.result()
        if g is None: print(int(r.tic),'no gaia series',flush=True); continue
        try:
            o=analyse(r,s,g); R.append(o); (pd.concat([old,pd.DataFrame(R)],ignore_index=True) if done else pd.DataFrame(R)).to_csv(fn,index=False)
            print(f"{o['tic']} k{o['known']} T{o['T']:.1f} c{o['bprp']:.2f} P={o['P']:.5f} TESS {100*o['depth']:.2f}% | G n={o.get('g_n')} in={o.get('g_nin')} mean {100*o.get('g_dep',np.nan):.2f}% [{o.get('g_all','')}] sc={100*o.get('g_sc',np.nan):.2f}% sig={o.get('g_sig',np.nan):.1f} outdips={o.get('g_outdip')} | BP {100*o.get('bp_dep',np.nan):.2f}+-{100*o.get('bp_sc',np.nan)/max(1,o.get('bp_nin',1))**.5:.2f} RP {100*o.get('rp_dep',np.nan):.2f}+-{100*o.get('rp_sc',np.nan)/max(1,o.get('rp_nin',1))**.5:.2f}",flush=True)
        except Exception as e: print(int(r.tic),'ERR',repr(e)[:150])
d=pd.DataFrame(R)
if done: d=pd.concat([old,d],ignore_index=True)
d.to_csv(fn,index=False)
