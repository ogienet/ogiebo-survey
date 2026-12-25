# my own check of the twin-star case in the Gaia spectra: two equal stars on a 2P orbit, lines at g +- K sin(phase), against one star at rest
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from vsini16 import *
def sp(tic):
    z=zipfile.ZipFile(f'{WK}rvs_{tic}.zip'); r=pd.read_csv(f'{O}{tic}_EPOCH_PARAMETERS_RVS_SINGLE.dat'); tt=dict(zip(r.transit_id.astype('int64'),r.obs_time_rv.astype(float)+2455197.5-2457000)); D=[]
    for n in z.namelist():
        d=pd.read_csv(io.BytesIO(z.read(n))); tid=int(d.transit_id.iloc[0]); w,f,e=d.wavelength.values.astype(float),d.flux.values.astype(float),d.flux_error.values.astype(float); q=np.isfinite(f)&np.isfinite(e)&(w>846.6)&(w<869.4); w,f,e=w[q],f[q],e[q]
        if len(w)<300 or not np.isfinite(tt.get(tid,np.nan)): continue
        q=np.abs(f-np.median(f))<6*1.4826*np.median(np.abs(f-np.median(f))); D.append((tt[tid],w[q],f[q],e[q]))
    return D
def ll(w,f,e,m):
    x=(w-858)/12; a=m/e; b=a*x; d=f/e; aa,ab,bb,ad,bd=a@a,a@b,b@b,a@d,b@d; return .5*(bb*ad*ad-2*ab*ad*bd+aa*bd*bd)/(aa*bb-ab*ab)
for tic in [int(a) for a in sys.argv[1:]]:
    P,T0,_=EP[tic]; D=sp(tic); M=float(NOM[tic][0]); v0=V[np.load(f'{O}rvL_{tic}.npz')['L'].sum(0).argmax()]; res=[]
    for key in sorted(TM,key=lambda a:abs(a-TE[tic]))[:2]:
        for s in TM[key]:
            x=np.load(f'{HW}tmpl_{s}.npz'); q=np.isfinite(x['f']); w0,f0=x['w'][q],x['f'][q]; gv=np.arange(v0-24,v0+25,4.); T=lambda w,v: np.interp(w/(1+v/c0),w0,f0)
            one=max(sum(ll(w,f,e,T(w,g)) for t,w,f,e in D) for g in gv); Ks=np.arange(56,113,4.); Z=np.array([[sum(ll(w,f,e,.5*T(w,g-K*np.sin(np.pi*(t-T0)/P))+.5*T(w,g+K*np.sin(np.pi*(t-T0)/P))) for t,w,f,e in D) for g in gv] for K in Ks]); res.append((key,s,one,Z.max(),Ks[Z.max(1).argmax()]))
    b=max(res,key=lambda r:r[2]); bt=max(r[3] for r in res); Kx=[29.785*(1000)**0*0+ (2*np.pi*((2*m*(2*P/365.25)**2)**(1/3))/(2*P/365.25))*4.74047/2 for m in (.6,M)]
    print(f"{NAME[tic]} {tic}: {len(D)} spectra; best single star vs best twin pair (K 56-112 km/s): lnL twin - single = {bt-b[2]:+.1f} (same template: "+' '.join(f"{r[0]}:{r[3]-r[2]:+.1f}@K{r[4]:.0f}" for r in res)+f"); twins of 0.6-{M:.2f} Msun would move {Kx[0]:.0f}-{Kx[1]:.0f} km/s each",flush=True)
