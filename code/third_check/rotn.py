# rotation from TESS (per sector, dips masked, own apertures), ZTF g/r and Gaia G; amplitude and significance at P and 2P
import sys, os; sys.path.insert(0,'/home/claude/skeptic3/code'); from lc import *
from astropy.timeseries import LombScargle
def ls_design(t,y,w,f,nh=1):
    X=[np.ones_like(t)]
    for h in range(1,nh+1): X+=[np.cos(2*np.pi*h*f*t),np.sin(2*np.pi*h*f*t)]
    X=np.array(X).T; A=X*np.sqrt(w)[:,None]; c,*_=np.linalg.lstsq(A,y*np.sqrt(w),rcond=None); return c,((A@c-y*np.sqrt(w))**2).sum()
def ztf(tic):
    f=f'/home/claude/skeptic2/ztf/{tic}.pkl'
    if not os.path.exists(f): return {}
    z=pd.read_pickle(f); fc=[c for c in z.columns if 'filt' in c.lower()][0]; o={}
    for fid,nm in ((1,'g'),(2,'r'),(3,'i')):
        L=[]
        for k in z[(z.sep<1.8)&(z[fc]==fid)].itertuples():
            lc=k.lightcurve; h,m,e,c=[np.asarray(lc[a]) if isinstance(lc,dict) else np.array([q[a] for q in lc]) for a in ('hmjd','mag','magerr','catflags')]; ok=(c<32768)&np.isfinite(m)
            if ok.sum()<20: continue
            t=h[ok].astype(float)+2400000.5-2457000; fl=10**(-0.4*(m[ok]-np.median(m[ok]))); L.append(np.c_[t,fl,e[ok]*.921,np.full(ok.sum(),len(L))])
        if L: o[nm]=np.vstack(L)
    return o
if __name__=='__main__':
    for tic in EP:
        P,T0,D=EP[tic]; Dd=D/24; S=np.load(f'{O}{tic}_ap.npy',allow_pickle=True); print(f"\nTIC {tic}  P={P:.4f}  2P={2*P:.4f}"); 
        fg=np.arange(1/14.,1/0.35,0.004); tot=np.zeros(len(fg)); n0=0; line=[]
        for s in S:
            if tic==384880905 and s['sec']==57: continue
            g=s['gq']&(np.abs(s['bk'])<6*1.4826*np.median(np.abs(s['bk'][s['gq']]))); t=s['t'][g]; y=s['L'][g,1]; o=np.abs(phase(t,P,T0))>.62*Dd; t,y=t[o],y[o]; y=y/np.median(y)-1
            # per orbit chunk straight line (scattered light / temperature), then 1-h bins
            seg=np.split(np.arange(len(t)),np.where(np.diff(t)>.8)[0]+1); b=[]
            y2=np.full(len(t),np.nan)
            for k in seg:
                if len(k)<50: continue
                x=(t[k]-t[k].mean()); c=np.polyfit(x,y[k],1); r=y[k]-np.polyval(c,x); q=np.abs(r-np.median(r))<5*1.4826*np.median(np.abs(r-np.median(r))); c=np.polyfit(x[q],y[k][q],1); r=y[k]-np.polyval(c,x); r[np.abs(r)>5*1.4826*np.median(np.abs(r))]=np.nan; y2[k]=r/s['cfC'][1]
            q=np.isfinite(y2); bi=np.floor(t[q]*24).astype(int); u,inv,cnt=np.unique(bi,return_inverse=True,return_counts=True); tb=np.bincount(inv,t[q])/cnt; yb=np.bincount(inv,y2[q])/cnt; q=cnt>=0.5*np.median(cnt); tb,yb=tb[q],yb[q]*100
            ls=LombScargle(tb,yb,normalization='standard'); p=ls.power(fg); j=p.argmax(); am=lambda f: np.hypot(*ls.model_parameters(f)[1:]); amb=np.array([am(f) for f in np.arange(.1,1.6,.03)])
            line.append(f"S{s['sec']}: {1/fg[j]:.2f}d amp {am(fg[j]):.2f}% pow {p[j]:.2f} | P {am(1/P):.2f} 2P {am(.5/P):.2f} (typical {np.median(amb):.2f})"); tot+=-0.5*len(tb)*np.log(1-p); n0+=len(tb)
        for l in line: print('   TESS',l)
        k=np.argsort(tot)[::-1]; pk=[]
        for j in k:
            if all(abs(fg[j]-f)>.05 for f in pk): pk.append(fg[j])
            if len(pk)==4: break
        print('   TESS summed over sectors, best periods:',', '.join(f"{1/f:.2f}d ({tot[np.abs(fg-f).argmin()]:.0f})" for f in pk),f"| at P {tot[np.abs(fg-1/P).argmin()]:.0f}, at 2P {tot[np.abs(fg-.5/P).argmin()]:.0f}")
        z=ztf(tic); ser=[]
        for nm in ('g','r'):
            if nm not in z: continue
            a=z[nm]; t=a[:,0]; o=np.abs(phase(t+69.184/86400,P,T0))>.6*Dd; a=a[o]; t=a[:,0]; y=a[:,1].copy()
            sea=np.floor((t-58200+57000-0.0)/365.25+0.5); key=a[:,3]*100+sea
            for u in np.unique(key):
                q=key==u; y[q]=y[q]/np.median(y[q]) if q.sum()>=8 else np.nan
            q=np.isfinite(y)&(np.abs(y-1)<.08); s_=1.4826*np.nanmedian(np.abs(y[q]-1)); q&=np.abs(y-1)<4.5*max(s_,.005); 
            if q.sum()>=40: ser.append((nm,t[q],100*(y[q]-1),100*np.hypot(a[q,2],.004)))
        gg=pd.read_csv(f'/home/claude/skeptic2/gaia/{tic}_EPOCH_PHOTOMETRY.dat')[['g_obs_time','g_flux','g_flux_error']].dropna().to_numpy(float); t=gg[:,0]+2455197.5-2457000; o=np.abs(phase(t,P,T0))>.6*Dd; y=100*(gg[o,1]/np.median(gg[o,1])-1); t=t[o]; q=np.abs(y-np.median(y))<5*1.4826*np.median(np.abs(y-np.median(y))); ser.append(('G',t[q],y[q],np.full(q.sum(),max(.1,np.std(y[q])))))
        f=np.arange(1/70.,2.0,1/30000.); joint=np.zeros(len(f)); 
        for nm,t,y,e in ser:
            ls=LombScargle(t,y,e); p=ls.power(f,normalization='standard'); L=-0.5*len(t)*np.log(np.clip(1-p,1e-9,1)); joint+=L; j=p.argmax(); am=lambda fr: np.hypot(*ls.model_parameters(fr)[1:]); fap=ls.false_alarm_probability(p[j],maximum_frequency=2.0,method='baluev')
            print(f"   {nm}: n={len(t)} rms {np.std(y):.2f}%  best {1/f[j]:.3f}d amp {am(f[j]):.2f}% FAP {fap:.1e} | amp at P {am(1/P):.2f} 2P {am(.5/P):.2f} (noise {np.std(y)*np.sqrt(2/len(t))*1.0:.2f})")
        k=np.argsort(joint)[::-1]; pk=[]
        for j in k[:200000]:
            if all(abs(f[j]-g_)>.003 for g_ in pk): pk.append(f[j])
            if len(pk)==6: break
        print('   joint ground+Gaia best periods:',', '.join(f"{1/g_:.3f}d ({joint[int(round((g_-f[0])*30000))]:.1f})" for g_ in pk),flush=True)
