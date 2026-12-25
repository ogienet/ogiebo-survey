# as twolines6, with the hidden star's lines broadened by VB km/s (a star locked to its orbit spins at 50.6 R/P km/s)
import sys, os; sys.path.insert(0,'/home/claude/skeptic3/code16'); from rv import *; from vsini16 import broaden
tic=int(sys.argv[1]); fB=float(sys.argv[2]); KB=float(sys.argv[3]); As=[int(x) for x in TM[int(sys.argv[4])]]; Bl=[int(x) for x in TM[int(sys.argv[5])]]; NS=int(sys.argv[6]); VB=float(sys.argv[7]) if len(sys.argv)>7 else 0.
def tm(s): x=np.load(f'{HW}tmpl_{s}.npz'); q=np.isfinite(x['f']); return x['w'][q],x['f'][q]
P,T0,_=EP[tic]; z=zipfile.ZipFile(f'{WK}rvs_{tic}.zip'); r=pd.read_csv(f'{O}{tic}_EPOCH_PARAMETERS_RVS_SINGLE.dat'); tt=dict(zip(r.transit_id.astype('int64'),r.obs_time_rv.astype(float)+2455197.5-2457000)); D0=[]
for n in z.namelist():
    d=pd.read_csv(io.BytesIO(z.read(n))); tid=int(d.transit_id.iloc[0]); w,f,e=d.wavelength.values.astype(float),d.flux.values.astype(float),d.flux_error.values.astype(float); q=np.isfinite(f)&np.isfinite(e)&(w>846.6)&(w<869.4); w,f,e=w[q],f[q],e[q]
    if len(w)<300 or not np.isfinite(tt.get(tid,np.nan)): continue
    q=np.abs(f-np.median(f))<6*1.4826*np.median(np.abs(f-np.median(f))); w,f,e=w[q],f[q],e[q]
    D0.append((tt[tid],w,f,e))
def L(D,A,B,f_,K,gA,gB,sh=0.):
    wA,fA=A; wB,fB_=B; o=0
    for t,w,f,e in D:
        x=(w-858)/12; m=(1-f_)*np.interp(w/(1+gA/c0),wA,fA)
        if f_>0: m=m+f_*np.interp(w/(1+(gB-K*np.sin(2*np.pi*((t-T0)/P+sh)))/c0),wB,fB_)
        a=m/e; b=a*x; d=f/e; aa,ab,bb,ad,bd=a@a,a@b,b@b,a@d,b@d; o+=.5*(bb*ad*ad-2*ab*ad*bd+aa*bd*bd)/(aa*bb-ab*ab)
    return o
def best1(D,A,gs): l=[L(D,A,A,0,0,g,0) for g in gs]; j=int(np.argmax(l)); return l[j],gs[j]
def best2(D,A,B,f_,K,gs,sh=0.): return max(L(D,A,B,f_,K,g,g+d,sh) for g in gs for d in (-8,-4,0,4,8))
gs=np.arange(-140,141,8.); A=max((tm(s) for s in As),key=lambda a:best1(D0,a,gs)[0]); s1,g1=best1(D0,A,gs); gf=np.arange(g1-20,g1+21,4.); s1,g1=best1(D0,A,gf); B=tm(Bl[1]); B=(B[0],broaden(B[0],B[1],VB))
gn=np.arange(g1-12,g1+13,4.); mv=best2(D0,A,B,fB,KB,gn)-s1; st=best2(D0,A,B,fB,0.,gn)-s1; wr=[best2(D0,A,B,fB,KB,gn,sh)-s1 for sh in (.2,.35,.5,.65,.8)]
print(f"{NAME[tic]} {tic}: epochs {len(D0)}, best single star v={g1:.0f}; hidden star with {fB:.2f} of light moving +-{KB:.0f} km/s, lines broadened by {VB:.0f} km/s: dlnL {mv:+.1f}; same star not moving {st:+.1f}; wrong phases {np.round(wr,1)}",flush=True)
rng=np.random.default_rng(5); wA,fA=A; wB,fBt=B; G0=[];G1=[]
for lab,ff,G in (('single star',0.,G0),('hidden star',fB,G1)):
    for k in range(NS):
        N=[]
        for t,w,f,e in D0:
            x=(w-858)/12; m=(1-ff)*np.interp(w/(1+g1/c0),wA,fA)+(ff*np.interp(w/(1+(g1-KB*np.sin(2*np.pi*(t-T0)/P))/c0),wB,fBt) if ff else 0); c=np.linalg.lstsq(np.c_[m/e,m*x/e],f/e,rcond=None)[0]; mod=m*(c[0]+c[1]*x); s=np.std((f-mod)/e); N.append((t,w,mod+rng.normal(0,1,len(w))*e*s,e*s))
        a,ga=best1(N,A,gn); G.append(best2(N,A,B,fB,KB,np.arange(ga-8,ga+9,4.))-a)
print(f"   simulated spectra: single star gives {np.mean(G0):+.1f}+-{np.std(G0):.1f}; with the hidden moving star {np.mean(G1):+.1f}+-{np.std(G1):.1f}; separation {(np.mean(G1)-np.mean(G0))/np.hypot(np.std(G0),np.std(G1)):.1f} sigma")
