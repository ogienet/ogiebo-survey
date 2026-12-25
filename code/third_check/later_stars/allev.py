# all evidence at every hidden-star mass: dip shape + colours + brightness + second eclipse (fine.csv) + my own tide (tide_own.csv) + Gaia spectra (hidden star with locked, broadened lines moving at its own speed)
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from vsini16 import *; from blend import ms; from cfg16 import AP
def tm(s): x=np.load(f'{HW}tmpl_{s}.npz'); q=np.isfinite(x['f']); return x['w'][q],x['f'][q]
def spectra(tic):
    z=zipfile.ZipFile(f'{WK}rvs_{tic}.zip'); r=pd.read_csv(f'{O}{tic}_EPOCH_PARAMETERS_RVS_SINGLE.dat'); tt=dict(zip(r.transit_id.astype('int64'),r.obs_time_rv.astype(float)+2455197.5-2457000)); D=[]
    for n in z.namelist():
        d=pd.read_csv(io.BytesIO(z.read(n))); tid=int(d.transit_id.iloc[0]); w,f,e=d.wavelength.values.astype(float),d.flux.values.astype(float),d.flux_error.values.astype(float); q=np.isfinite(f)&np.isfinite(e)&(w>846.6)&(w<869.4); w,f,e=w[q],f[q],e[q]
        if len(w)<300 or not np.isfinite(tt.get(tid,np.nan)): continue
        q=np.abs(f-np.median(f))<6*1.4826*np.median(np.abs(f-np.median(f))); D.append((tt[tid],w[q],f[q],e[q]))
    return D
def ll(w,f,e,m):
    x=(w-858)/12; a=m/e; b=a*x; d=f/e; aa,ab,bb,ad,bd=a@a,a@b,b@b,a@d,b@d; return .5*(bb*ad*ad-2*ab*ad*bd+aa*bd*bd)/(aa*bb-ab*ab)
near=lambda t: min(TM,key=lambda a:abs(a-t))
if __name__=='__main__':
    TIDE=pd.read_csv(O+'tide_own.csv').set_index('tic'); F=pd.read_csv(O+('dustgaia/fine.csv' if os.environ.get('DUST') else 'fine.csv')); rows=[]
    for tic in [int(a) for a in sys.argv[1:]]:
        P,T0,_=EP[tic]; D=spectra(tic); R=TIDE.loc[tic]; q=F[(F.tic==tic)&(F.fT<.5)].copy(); q=q[q.tot2<q.tot2.min()+25]; rB=np.array([ms(m)[0] for m in q.MB]); aB=(74.6*(q.MB+q.mc)*P**2)**(1/3)/rB; q['ppm']=1.35*(q.mc/q.MB)*(1/aB)**3*q.fT*1e6; q['tide']=((q.ppm-R.ppm)/R.eppm)**2-((R.ppm_per_mj-R.ppm)/R.eppm)**2; q['K']=28.4329e-3*q.mc*1047.6*(q.MB+q.mc)**(-2/3)*(P/365.25)**(-1/3)
        v0=V[np.load(f'{O}rvL_{tic}.npz')['L'].sum(0).argmax()]; gs=np.arange(v0-20,v0+21,4.); As=[tm(s) for k in sorted(TM,key=lambda a:abs(a-TE[tic]))[:2] for s in TM[k]]; one=[max(sum(ll(w,f,e,np.interp(w/(1+g/c0),*A)) for t,w,f,e in D) for g in gs) for A in As]; A=As[int(np.argmax(one))]; s1=max(one); g1=gs[int(np.argmax([sum(ll(w,f,e,np.interp(w/(1+g/c0),*A)) for t,w,f,e in D) for g in gs]))]; gn=np.arange(g1-12,g1+13,4.)
        sel=np.unique(np.linspace(0,len(q)-1,min(len(q),6)).astype(int)); sp=[]
        for i in sel:
            r=q.iloc[i]; RB,TB,_,_=ms(r.MB); b=max((tm(s) for s in TM[near(TB)][:1]),key=lambda x:1); B=(b[0],broaden(b[0],b[1],50.6*RB/P)); f_=r.fT; sn=[np.sin(2*np.pi*(t-T0)/P) for t,*_ in D]
            sp.append(max(sum(ll(w,f,e,(1-f_)*np.interp(w/(1+g/c0),*A)+f_*np.interp(w/(1+(g+d-r.K*s)/c0),*B)) for (t,w,f,e),s in zip(D,sn)) for g in gn for d in (-8,-4,0,4,8))-s1)
        q['spec']=-2*np.interp(q.MB,q.MB.values[sel],sp); q['all']=q.tot2+q.tide+q.spec; b=q.loc[q['all'].idxmin()]; c=q.loc[q.tot2.idxmin()]; ok=q[q['all']<9]
        print(f"{NAME[tic]} {tic}: dip+second eclipse alone {c.tot2:+.1f} at {c.MB:.2f} | everything {b['all']:+.1f} at {b.MB:.2f} Msun ({100*b.fT:.0f}% of light, hider {b.mc:.2f} Msun): dip+2nd {b.tot2:+.1f}, tide {b.tide:+.1f} (needs {b.ppm:.0f} ppm, seen {R.ppm:.0f}+-{R.eppm:.0f}), spectra {b.spec:+.1f} (K {b.K:.0f}) | still allowed: "+(f"{ok.MB.min():.2f}-{ok.MB.max():.2f} Msun" if len(ok) else 'none')+"   ["+' '.join(f"{m:.2f}:{x:+.1f}" for m,x in zip(q.MB.values[sel],q['all'].values[sel]))+"]",flush=True); rows+=[(tic,r.MB,r.fT,r.mc,r.tot2,r.tide,r.spec,r['all']) for _,r in q.iterrows()]
    pd.DataFrame(rows,columns=['tic','MB','fT','mc','dip2','tide','spec','all']).to_csv(O+('allev_gaia.csv' if os.environ.get('DUST') else 'allev.csv'),index=False)
