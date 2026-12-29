# (1) Gaia's own epoch RVs against phase; (2) own per-epoch template likelihood from the RVS spectra, K at P and at 2P, per-epoch strength, scrambled-phase null
import sys, zipfile, io; sys.path.insert(0,'/home/claude/skeptic5b/code'); from lc import *
c0=299792.458; import os; WK=os.environ['RVSDIR'] if os.environ.get('RVSDIR') else O if os.environ.get('SKSET') in ('f','g','n') else '/home/claude/east/work/' if os.environ.get('SKSET')=='e' else '/home/claude/work/'; HW='/home/claude/work/'
TM={4261:[5559266893257154176,6171492074455952128,1064092479891020800],4776:[1568610571482444032,4865826693691966464,6488532477048917760],5240:[6512940226435062656,1107146846976017152,5060105897197110144],5861:[6786890622306367872,551601966927894656,1122811657854754560]}
from cfg16 import AP,TG,NOM
TE={t:float(AP[TG[t][2]].teff_gspphot) for t in EP}
MS={t:float(NOM[t][0]) for t in EP}
def tmpl(te):
    k=min(TM,key=lambda a:abs(a-te)); T=[np.load(f'{HW}tmpl_{s}.npz') for s in TM[k]]; w=T[0]['w']; f=np.nanmean([np.interp(w,x['w'][np.isfinite(x['f'])],x['f'][np.isfinite(x['f'])]) for x in T],0); return w,f,k
V=np.arange(-600,601,4.0)
def epochs(tic):
    z=zipfile.ZipFile(f'{WK}rvs_{tic}.zip'); r=pd.read_csv(f'{O}{tic}_EPOCH_PARAMETERS_RVS_SINGLE.dat'); tt=dict(zip(r.transit_id.astype('int64'),r.obs_time_rv.astype(float)+2455197.5-2457000)); w0,f0,k=tmpl(TE[tic]); L=[];T=[]; 
    for n in z.namelist():
        d=pd.read_csv(io.BytesIO(z.read(n))); tid=int(d.transit_id.iloc[0]); w,f,e=d.wavelength.values.astype(float),d.flux.values.astype(float),d.flux_error.values.astype(float); q=np.isfinite(f)&np.isfinite(e)&(w>846.6)&(w<869.4); w,f,e=w[q],f[q],e[q]
        if len(w)<300 or not np.isfinite(tt.get(tid,np.nan)): continue
        q=np.abs(f-np.median(f))<6*1.4826*np.median(np.abs(f-np.median(f))); w,f,e=w[q],f[q],e[q]; x=(w-858)/12; l=np.zeros(len(V))
        for j,v in enumerate(V):
            m=np.interp(w/(1+v/c0),w0,f0); A=np.array([m/e,m*x/e]).T; c,res,_,_=np.linalg.lstsq(A,f/e,rcond=None); l[j]=-.5*((f/e-A@c)**2).sum()
        # rescale to unit reduced chi2
        chi=-2*l.max()/(len(w)-3); L.append(l/max(chi,.5)); T.append(tt[tid])
    return np.array(T),np.array(L),k
def lnK(T,L,P,T0,K,G):
    s=np.sin(2*np.pi*(T-T0)/P); out=np.zeros((len(K),len(G)))
    for i,k in enumerate(K):
        for j,g in enumerate(G):
            v=g-k*s; q=(v-V[0])/4.; a=np.clip(np.floor(q).astype(int),0,len(V)-2); u=q-a; out[i,j]=((1-u)*L[np.arange(len(L)),a]+u*L[np.arange(len(L)),a+1]).sum()
    return out
if __name__=='__main__':
    for tic in EP:
        P,T0,D=EP[tic]; r=pd.read_csv(f'{O}{tic}_EPOCH_PARAMETERS_RVS_SINGLE.dat'); 
        rc=[c for c in r.columns if 'rad' in c.lower() or c.startswith('rv')]; 
        T,L,k=epochs(tic); np.savez(f'{O}rvL_{tic}.npz',T=T,L=L); S=L.sum(0); j=S.argmax(); flat=np.median(S); best=V[L.argmax(1)]; pk=L.max(1)-np.median(L,1)
        K=np.arange(-150,151,5.); G=np.arange(V[j]-60,V[j]+61,4.); Z=lnK(T,L,P,T0,K,G); p=np.exp(Z-Z.max()).sum(1); p/=p.sum(); c=np.cumsum(p); q=lambda x: np.interp(x,c,K+(K[1]-K[0])/2); i0=np.abs(K).argmin(); g0=Z.max()-Z[i0].max()
        a=(74.6*MS[tic]*P**2)**(1/3); mj=lambda KK: KK*1000/28.43*(MS[tic])**(2/3)*(P/365.25)**(1/3)
        Z2=lnK(T,L,2*P,T0,K,G); Z3=lnK(T,L,2*P,T0+P/2,K,G); rng=np.random.default_rng(1); nul=[]
        for _ in range(60): z=lnK(T,L,P,T0+rng.uniform()*P,K[::3],G[::3]); nul.append(z.max()-z[np.abs(K[::3]).argmin()].max())
        print(f"\n{NAME[tic]} TIC {tic} template {k} n={len(T)}: stack v={V[j]:.0f} strength {S[j]-flat:.0f}; K at P: {q(.5):+.1f} [{q(.16):+.1f},{q(.84):+.1f}] km/s 99.7% upper {q(.9985):.1f} -> upper mass {mj(max(q(.975),0)):.0f} (2s) {mj(max(q(.9985),0)):.0f} (3s) MJ; gain over K=0 {g0:.1f} (scrambled 95% {np.percentile(nul,95):.1f}) | 2P: best K {K[Z2.max(1).argmax()]:.0f} gain {Z2.max()-Z2[i0].max():.1f}; 2P quarter-shift gain {Z3.max()-Z3[i0].max():.1f}")
        good=pk>8; print(f"   epochs with a clear peak {good.sum()}: scatter of best v {np.std(best[good]) if good.sum()>2 else np.nan:.1f} km/s, robust {1.4826*np.median(np.abs(best[good]-np.median(best[good]))) if good.sum()>2 else np.nan:.1f}")
        rvc='radial_velocity' if 'radial_velocity' in r.columns else [c for c in r.columns if 'rad_vel' in c.lower() or 'radial' in c.lower()][0]; ec=[c for c in r.columns if ('error' in c.lower() and ('rv' in c.lower() or 'rad' in c.lower()))][0]
        t=r.obs_time_rv.astype(float).values+2455197.5-2457000; v=r[rvc].astype(float).values; e=r[ec].astype(float).values; ok=np.isfinite(v)&np.isfinite(e)&np.isfinite(t); t,v,e=t[ok],v[ok],e[ok]; ph=((t-T0)/P)%1; m=np.median(v); x=(v-m)/np.hypot(e,2); 
        A=np.c_[np.ones(len(t)),-np.sin(2*np.pi*ph)]; W=1/np.hypot(e,2)**2; q_=np.abs(x)<4; cc=np.linalg.lstsq(A[q_]*np.sqrt(W[q_])[:,None],v[q_]*np.sqrt(W[q_]),rcond=None)[0]; Cv=np.linalg.pinv((A[q_]*W[q_][:,None]).T@A[q_]); red=(W[q_]*(v[q_]-A[q_]@cc)**2).sum()/max(1,q_.sum()-2)
        print(f"   Gaia epoch RVs ({rvc}): n={len(v)} median {m:.1f} robust sd {1.4826*np.median(np.abs(v-m)):.1f} median err {np.median(e):.1f}; outliers >4 sig {int((~q_).sum())}: "+' '.join(f"{a:.0f}({b:.0f})@{c_:.2f}" for a,b,c_ in zip(v[~q_],e[~q_],ph[~q_]))+f" | K at P (outliers out) {cc[1]:+.1f}+-{np.sqrt(Cv[1,1]*max(1,red)):.1f} red chi2 {red:.2f}",flush=True)
