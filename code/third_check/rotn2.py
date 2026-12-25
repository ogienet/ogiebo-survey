# joint fit of per-orbit offset+slope AND sinusoid (no pre-whitening bias); 1 harmonic; TESS each sector, then ZTF/Gaia limited to 1.25-60 d
import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from lc import *; from rotn import ztf
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def dchi(t,y,N,f,w=None):
    w=np.ones(len(t)) if w is None else w; sw=np.sqrt(w); Q,_=np.linalg.qr(N*sw[:,None]); r=y*sw; r=r-Q@(Q.T@r); s2=(r**2).sum(); out=np.zeros(len(f)); amp=np.zeros(len(f))
    for i,g in enumerate(f):
        X=np.c_[np.cos(2*np.pi*g*t),np.sin(2*np.pi*g*t)]*sw[:,None]; X=X-Q@(Q.T@X); M=X.T@X; b=X.T@r
        try: c=np.linalg.solve(M+1e-9*np.trace(M)*np.eye(2),b)
        except Exception: continue
        out[i]=(c@b)/s2; amp[i]=np.hypot(*c)
    return out,amp
fg=np.arange(1/16.,0.75,0.004); fig,ax=plt.subplots(7,1,figsize=(17,21))
for ia,tic in enumerate(EP):
    P,T0,D=EP[tic]; Dd=D/24; S=np.load(f'{O}{tic}_ap.npy',allow_pickle=True); tot=np.zeros(len(fg)); print(f"\nTIC {tic}  P={P:.4f} 2P={2*P:.4f}"); x0=0; bestper=[]
    for s in S:
        if tic==384880905 and s['sec']==57: continue
        g=s['gq']&(np.abs(s['bk'])<5*1.4826*np.median(np.abs(s['bk'][s['gq']]))); t=s['t'][g]; y=s['L'][g,1]; o=np.abs(phase(t,P,T0))>.62*Dd; t,y=t[o],y[o]; y=100*(y/np.median(y)-1)/s['cfC'][1]
        seg=np.split(np.arange(len(t)),np.where(np.diff(t)>.8)[0]+1); seg=[k for k in seg if t[k[-1]]-t[k[0]]>3]; T_=[];Y_=[];C_=[]
        for j,k in enumerate(seg):
            r=y[k]-np.median(y[k]); q=np.abs(r)<6*1.4826*np.median(np.abs(r)); b=np.floor(t[k][q]*12).astype(int); u,inv,cnt=np.unique(b,return_inverse=True,return_counts=True); v=cnt>=.4*np.median(cnt); T_.append((np.bincount(inv,t[k][q])/cnt)[v]); Y_.append((np.bincount(inv,y[k][q])/cnt)[v]); C_.append(np.full(v.sum(),j))
        T_=np.concatenate(T_);Y_=np.concatenate(Y_);C_=np.concatenate(C_); N=np.array([(C_==j)*1.0 for j in range(len(seg))]+[(C_==j)*(T_-T_[C_==j].mean()) for j in range(len(seg))]).T; p,a=dchi(T_,Y_,N,fg); j=p.argmax(); iP,i2=np.abs(fg-1/P).argmin(),np.abs(fg-.5/P).argmin(); per=1/fg
        near=(per>1.3)&(per<9); print(f"   S{s['sec']}: best {per[j]:.2f}d explains {100*p[j]:.0f}% (amp {a[j]:.2f}%) | at P {100*p[iP]:.0f}% (amp {a[iP]:.2f}) at 2P {100*p[i2]:.0f}% (amp {a[i2]:.2f}); median 1.3-9 d {100*np.median(p[near]):.0f}% (amp {np.median(a[near]):.2f}); rms {np.std(Y_):.2f}%"); tot+=-0.5*len(T_)/6*np.log(1-p)
        ax[ia].plot(T_-T_[0]+x0,Y_,'.',ms=3); ax[ia].text(x0,ax[ia].get_ylim()[1] if False else np.percentile(Y_,99.5),f"S{s['sec']}"); x0+=T_[-1]-T_[0]+3
    ax[ia].set_title(f"TIC {tic}  P={P:.3f}  2P={2*P:.3f}  raw flux, dips masked, dilution corrected (%)",fontsize=10); ax[ia].grid(alpha=.3); ax[ia].set_xticks(np.arange(0,x0,5))
    k=np.argsort(tot)[::-1]; pk=[]
    for j in k:
        if all(abs(fg[j]-f)>.035 for f in pk): pk.append(fg[j])
        if len(pk)==4: break
    print('   TESS all sectors:',', '.join(f"{1/f:.2f}d ({tot[np.abs(fg-f).argmin()]:.0f})" for f in pk),f"| at P {tot[np.abs(fg-1/P).argmin()]:.0f}, at 2P {tot[np.abs(fg-.5/P).argmin()]:.0f}")
    # ground + Gaia, season offsets fitted jointly
    ser=[]; z=ztf(tic)
    for nm in ('g','r'):
        if nm not in z: continue
        a=z[nm]; o=np.abs(phase(a[:,0]+.0008,P,T0))>.6*Dd; a=a[o]; key=a[:,3]*100+np.floor((a[:,0]-1200)/365.25); u,inv,cnt=np.unique(key,return_inverse=True,return_counts=True); y=100*(a[:,1]-1); med=np.array([np.median(y[inv==i]) for i in range(len(u))])[inv]; sg=1.4826*np.median(np.abs(y-med)); q=(cnt[inv]>=8)&(np.abs(y-med)<4.5*sg)
        if q.sum()>=60: ser.append((nm,a[q,0],y[q],np.array([(inv[q]==i)*1. for i in np.unique(inv[q])]).T,1/(np.hypot(100*a[q,2],.3)**2)))
    gg=pd.read_csv(f'/home/claude/skeptic2/gaia/{tic}_EPOCH_PHOTOMETRY.dat')[['g_obs_time','g_flux','g_flux_error']].dropna().to_numpy(float); t=gg[:,0]+2455197.5-2457000; o=np.abs(phase(t,P,T0))>.6*Dd; y=100*(gg[o,1]/np.median(gg[o,1])-1); t=t[o]; q=np.abs(y-np.median(y))<4.5*1.4826*np.median(np.abs(y-np.median(y))); ser.append(('G',t[q],y[q],np.c_[np.ones(q.sum()),(t[q]-t[q].mean())/900],np.ones(q.sum())))
    f=np.arange(1/60.,0.8,1/14000.); J=np.zeros(len(f))
    for nm,t,y,N,w in ser:
        p,a=dchi(t,y,N,f,w); J+=-0.5*len(t)*np.log(1-p); j=p.argmax(); nu=lambda P_: a[np.abs(f-1/P_).argmin()]; print(f"   {nm}: n={len(t)} best {1/f[j]:.3f}d amp {a[j]:.2f}% dlnL {-0.5*len(t)*np.log(1-p[j]):.1f} | amp at P {nu(P):.2f} 2P {nu(2*P):.2f}, typical {np.median(a):.2f}")
    k=np.argsort(J)[::-1]; pk=[]
    for j in k:
        if all(abs(f[j]-g_)>.0035 for g_ in pk): pk.append(f[j])
        if len(pk)==5: break
    print('   joint:',', '.join(f"{1/g_:.3f}d ({J[np.abs(f-g_).argmin()]:.1f})" for g_ in pk),f"| at P {J[np.abs(f-1/P)<.0004].max():.1f} at 2P {J[np.abs(f-.5/P)<.0004].max():.1f}",flush=True)
plt.tight_layout(); plt.savefig(O+'raw_rot.png',dpi=60)
