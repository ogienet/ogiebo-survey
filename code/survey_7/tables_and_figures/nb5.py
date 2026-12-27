"""stars within 6 arcsec of each candidate in Gaia DR4: brightness, what eclipse of that star would be needed, and whether Gaia's own history of that star shows it; also distance and motion, for bound companions"""
import sys,os,urllib.request,time,concurrent.futures as cf; sys.path.insert(0,'/home/claude/p7'); import numpy as np,pandas as pd,mk5 as M; from bases import B
n=pd.concat([pd.read_csv(f'/home/claude/{v[0]}/gaia/neighbours.csv',dtype={'source_id':'int64'}) for v in B.values()]).drop_duplicates('source_id'); T=M.T; O='/home/claude/p7/nb/'
def get(i):
    f=O+f'{i}.csv'
    if not os.path.exists(f):
        for k in range(4):
            try: b=urllib.request.urlopen(f"https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&ID=Gaia+DR4+{i}&RELEASE=Gaia+DR4&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD",timeout=200).read(); open(f,'wb').write(b); break
            except Exception as e: err=repr(e)[:120]; time.sleep(4)
        else: return i,None,err
    try: d=pd.read_csv(f); assert 'g_flux' in d; return i,d,''
    except Exception as e: return i,None,'no history '+repr(e)[:60]
def fold(d,P,T0,T14):
    y=d.g_flux.values.astype(float); t=d.g_obs_time.values.astype(float); e=d.g_flux_error.values.astype(float); t=t+2455197.5-2457000 if np.nanmedian(t)<3500 and np.nanmedian(t)>1500 else t; q=np.isfinite(y)&np.isfinite(t)&np.isfinite(e); y,t,e=y[q],t[q],e[q]; m=np.median(y); y=y/m; e=e/m; x=(t-T0+P/2)%P-P/2; ins=np.abs(x)<T14/48*.8; out=np.abs(x)>T14/48*1.2; s=1.4826*np.median(np.abs(y[out]-np.median(y[out]))); k=int(ins.sum())
    return (0,np.nan,np.nan,len(y),s*100) if k==0 else (k,(np.median(y[out])-y[ins].mean())*100,max(s,np.median(e))/np.sqrt(k)*100,len(y),s*100)
L=[]
for t in M.ORDER:
    r=T.loc[t]; a=n[n.source_id==int(r.dr4)].iloc[0]; d=n[(n.source_id!=int(r.dr4))].copy(); d['sep']=np.hypot((d.ra-a.ra)*np.cos(np.radians(a.dec)),d.dec-a.dec)*3600; d=d[d.sep<6].sort_values('sep')
    for q in d.itertuples():
        dg=q.phot_g_mean_mag-a.phot_g_mean_mag; need=r.depth/1e4*10**(.4*dg); plx=(q.parallax-a.parallax)/np.hypot(q.parallax_error,a.parallax_error) if np.isfinite(q.parallax) else np.nan; dpm=np.hypot(q.pmra-a.pmra,q.pmdec-a.pmdec) if np.isfinite(q.pmra) else np.nan; L.append((t,int(q.source_id),q.sep,dg,need,plx,dpm,q.ruwe if hasattr(q,'ruwe') else np.nan))
if __name__=='__main__':
    ask=[x[1] for x in L if x[4]<100]
    with cf.ThreadPoolExecutor(3) as ex: R={i:(d,er) for i,d,er in ex.map(get,ask)}
    for t,i,sep,dg,need,plx,dpm,ru in L:
        r=T.loc[t]; s=f'{M.NAME[t]} {t} neighbor {i} {sep:.1f}" dG {dg:+.2f} would need {need:.0f}% | parallax differs {plx:+.1f} sigma, motion {dpm:.1f} mas/yr, ruwe {ru:.1f}'
        if i in R and R[i][0] is not None: k,dep,se,N,sc=fold(R[i][0],r.P,r.Tc-2457000,r.T14); s+=f' | Gaia {N} points, scatter {sc:.1f}%, {k} in the dip: {dep:.1f} +- {se:.1f}% -> {(need-dep)/se if se==se else np.nan:.1f} sigma below need'
        elif i in R: s+=' | '+R[i][1]
        print(s,flush=True)
