import sys; from vetlib import *
c=pd.read_csv('work/pass1.csv'); done=set()
if os.path.exists('work/vet2.csv'): done=set(pd.read_csv('work/vet2.csv').tic)
c=c[(c.known==0)&(~c.tic.isin(done))].drop_duplicates('tic'); lim=int(sys.argv[1]) if len(sys.argv)>1 else 100; c=c.head(lim); print(len(c),'to vet')
idm={}
for i in range(0,len(c),100): idm.update(gaia_ids(c.gaia.values[i:i+100]))
R=[]
for _,r in c.iterrows():
    try:
        L=lcs(r.gaia,r.ra,r.dec); t,y,w,s=join(L)
        if len(t)<300: continue
        o=dict(tic=int(r.tic),gaia=int(r.gaia),dr4=idm.get(int(r.gaia),0),ra=r.ra,dec=r.dec,T=r['T'],bprp=r.BP-r.RP,src=r.src,P1=r.P,secs=' '.join(str(l['sec']) for l in L))
        o['snr1']=r.snr
        e=ephem(t,y,w,r.P,r.dur,dP=0.0045 if len(L)>1 else 0.003); o.update(e)
        d,ed,n=box(t,y,w,e['P'],e['t0'],e['dur']); o['depth']=d; o['edepth']=ed
        # each sector separately
        ds=[box(t[s==k],y[s==k],w[s==k],e['P'],e['t0'],e['dur']) for k in sorted(set(s))]; o['persec']=' '.join(f'{int(k)}:{x[0]*1e3:.1f}+-{x[1]*1e3:.1f}' for k,x in zip(sorted(set(s)),ds))
        o['nsec_ok']=sum(1 for x in ds if x[0]/x[1]>4); o['nsec']=len(ds); o['nsec_bad']=sum(1 for x in ds if np.isfinite(x[0]) and x[0]<0.45*d-2*x[1])
        a=box(t,y,w,2*e['P'],e['t0'],e['dur']); b=box(t,y,w,2*e['P'],e['t0']+e['P'],e['dur']); o['odd']=a[0];o['even']=b[0];o['oe_sig']=abs(a[0]-b[0])/np.hypot(a[1],b[1])
        z=box(t,y,w,e['P'],e['t0']+e['P']/2,e['dur']); o['sec05']=z[0]; o['esec']=z[1]
        for k in ('aper','psf'):
            t2,y2,w2,s2=join(L,k)
            if len(t2)>200: q=box(t2,y2,w2,e['P'],e['t0'],e['dur']); o['d_'+k]=q[0]
        # Gaia epoch photometry at the TESS ephemeris
        g=gaia_epoch(o['dr4']) if o['dr4'] else None
        if g is not None:
            for band,fc in (('g','g_flux'),('bp','bp_flux'),('rp','rp_flux')):
                f=g[fc].values.astype(float); tt=g.btjd.values; er=g[fc+'_error'].values.astype(float); k=np.isfinite(f)&np.isfinite(er)&(er>0); f=f[k];tt=tt[k];er=er[k]
                if len(f)<8: continue
                m=np.median(f); f=f/m-1; er=er/m; x=ph(tt,e['P'],e['t0']); i=np.abs(x)<0.38*e['dur']; oo=np.abs(x)>0.62*e['dur']
                sc=1.4826*np.median(np.abs(f[oo]-np.median(f[oo])))
                o[f'g_{band}_nin']=int(i.sum()); o[f'g_{band}_n']=len(f); o[f'g_{band}_sc']=sc
                if i.sum(): o[f'g_{band}_dep']=np.median(f[oo])-np.median(f[i]); o[f'g_{band}_mindep']=np.median(f[oo])-np.max(f[i]); o[f'g_{band}_maxdep']=np.median(f[oo])-np.min(f[i])
                o[f'g_{band}_outdip']=int(((np.median(f[oo])-f[oo])>max(0.5*d,5*sc)).sum())
        R.append(o); x=o
        print(f"{x['tic']} T{x['T']:.1f} P={x['P']:.6f} snr={x['snr']:.0f} dep={x['depth']*100:.2f}% dur={x['dur']*24:.2f}h secs[{x['persec']}] oe={x['oe_sig']:.1f} sec={x['sec05']*1e3:.1f}+-{x['esec']*1e3:.1f} | Gaia in={x.get('g_g_nin')} dep={100*x.get('g_g_dep',np.nan):.2f}% ({100*x.get('g_g_mindep',np.nan):.2f}-{100*x.get('g_g_maxdep',np.nan):.2f}) sc={100*x.get('g_g_sc',np.nan):.2f}% outdips={x.get('g_g_outdip')}",flush=True)
    except Exception as ex: print(int(r.tic),'ERR',repr(ex)[:150],flush=True)
d=pd.DataFrame(R); 
if os.path.exists('work/vet2.csv'): d=pd.concat([pd.read_csv('work/vet2.csv'),d],ignore_index=True)
d.to_csv('work/vet2.csv',index=False)
