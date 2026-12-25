import sys; sys.path.insert(0,'/home/claude/skeptic4/code')
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from astropy.timeseries import LombScargle
from ztfgaia import fit
from phys import harm,wmean
B='/home/claude/skeptic4/'; T=pd.read_csv(B+'targets_ref.csv')
def series(tic,fid):
    z=pd.read_pickle(f"{B}ztf/{tic}.pkl"); fc=[c for c in z.columns if 'filt' in c.lower()][0]; A=[]
    for gi,k in enumerate(z[(z.sep<1.8)&(z[fc]==fid)].itertuples()):
        lc=k.lightcurve; h,m,e,c=[np.asarray(lc[a]) if isinstance(lc,dict) else np.array([q[a] for q in lc]) for a in ('hmjd','mag','magerr','catflags')]
        ok=(c<32768)&np.isfinite(m)
        if ok.sum()<20: continue
        A.append(np.c_[h[ok].astype(float)+2400000.5-2457000+69.184/86400,10**(-0.4*(m[ok]-np.median(m[ok]))),e[ok]*0.921,np.full(ok.sum(),gi)])
    return np.vstack(A)
print('--- 355786219: remove the 3.600 d spot signal season by season, then remeasure'); tic=355786219; t=T[T.tic==tic].iloc[0]; P,T0,D=t.period_d,t.epoch_btjd,t.duration_h/24; Pr=3.600
for fid,nm in ((1,'g'),(2,'r')):
    a=series(tic,fid); tt,f,e,g=a.T; ph=((tt-T0+P/2)%P)-P/2; o=np.abs(ph)>0.6*D; sea=np.floor((tt-tt.min()-0)/365.25); F=f.copy()
    for s in np.unique(sea):
        for gi in np.unique(g):
            k=(sea==s)&(g==gi); q=k&o&(np.abs(f-np.median(f[k&o]) if (k&o).any() else 0)<0.12)
            if q.sum()<12: F[k]=np.nan; continue
            nh=2 if q.sum()>40 else 1; X=lambda x: np.column_stack([np.ones(len(x))]+[fn(2*np.pi*(j+1)*x/Pr) for j in range(nh) for fn in (np.cos,np.sin)]); c=np.linalg.lstsq(X(tt[q]),f[q],rcond=None)[0]; F[k]=f[k]/(X(tt[k])@c)
    ok=np.isfinite(F); tt,F,e,ph,o=tt[ok],F[ok],e[ok],ph[ok],o[ok]; n=np.round((tt-T0)/P).astype(int)
    d=fit(tt,F,e,P,T0,D); nul=[]
    for s in np.linspace(0.12,0.88,60):
        try: nul.append(fit(tt[o],F[o],e[o],P,T0,D,s)[0])
        except Exception: pass
    od=fit(tt[(n%2!=0)|o],F[(n%2!=0)|o],e[(n%2!=0)|o],P,T0,D); ev=fit(tt[(n%2==0)|o],F[(n%2==0)|o],e[(n%2==0)|o],P,T0,D); s5=fit(tt[o],F[o],e[o],P,T0,D,0.5)
    print(f"  {nm}: rms before {100*np.std(f[np.abs(f-1)<0.1]):.2f}% after {100*np.std(F[o&(np.abs(F-1)<0.1)]):.2f}%  depth {d[0]:.2f}+-{d[1]:.2f} (null {1.4826*np.median(np.abs(np.array(nul)-np.median(nul))):.2f}, n={d[2]})  odd {od[0]:.2f}+-{od[1]:.2f}({od[2]}) even {ev[0]:.2f}+-{ev[1]:.2f}({ev[2]}) phase0.5 {s5[0]:+.2f}+-{s5[1]:.2f}")
    x=F[o]; q=np.abs(x-1)<0.1; fr=np.linspace(0.26,0.30,8001); ls=LombScargle(series(tic,fid)[ok][o][q][:,0],f[ok][o][q],e[o][q]); p=ls.power(fr); print('     rotation peak',round(1/fr[p.argmax()],4),'d; 2P =',round(2*P,4),'; resolution',round(3.6**2/(tt.max()-tt.min()),4),'d')
print('--- 165223755 sector 21: significance of the 1.25 d signal'); tic=165223755; t=T[T.tic==tic].iloc[0]; P,T0,D=t.period_d,t.epoch_btjd,t.duration_h/24; L=np.load(f'{B}out/{tic}_lc.npy'); R=pd.read_csv(f'{B}out/{tic}_sectors.csv').set_index('sec')
for s in (21,48):
    l=L[L[:,2]==s]; x,y=l[:,0],l[:,1]; k=np.abs(((x-T0+P/2)%P)-P/2)>0.6*D; x,y=x[k],y[k]; z=(x-x.mean())/13; y=y/np.polyval(np.polyfit(z,y,4),z)-1; q=np.abs(y)<5*1.4826*np.median(np.abs(y)); x,y=x[q],100*y[q]*R.dprf[s]/R.dap[s]
    fr=np.arange(0.25,3,0.02); ls=LombScargle(x,y); am=np.array([np.sqrt((ls.model_parameters(g)[1:]**2).sum()) for g in fr]); at=lambda g: np.sqrt((ls.model_parameters(g)[1:]**2).sum())
    print(f"  S{s}: amp at 2P {at(0.5/P):.2f}% , at P {at(1/P):.2f}% ; other frequencies median {np.median(am):.2f}%, 95th pct {np.percentile(am,95):.2f}%, max {am.max():.2f}% at {1/fr[am.argmax()]:.2f} d")
print('--- injection test of the companion-mass (ellipsoidal) measurement: inject 600 ppm cos(2phi) dimming at both eclipses')
for tic in (165157353,289920797,400409254,137479581,233500698,252905402,252953399,103654754):
    t=T[T.tic==tic].iloc[0]; P,T0,D=t.period_d,t.epoch_btjd,t.duration_h/24; L=np.load(f'{B}out/{tic}_lc.npy'); R=pd.read_csv(f'{B}out/{tic}_sectors.csv'); R=R[(R.edap<1)&(R.wcs_dx.abs()<0.35)&(R.wcs_dy.abs()<0.35)]; res=[]
    for A in (0,600e-6):
        H=[];HE=[]
        for r in R.itertuples():
            l=L[L[:,2]==r.sec]; x,y=l[:,0],l[:,1]/np.median(l[:,1]); dil=r.dprf/r.dap; y=y*(1-A/dil*np.cos(4*np.pi*(x-T0)/P)); g=np.where(np.diff(x)>0.8)[0]
            for s in np.split(np.arange(len(x)),g+1):
                if len(s)<60 or x[s][-1]-x[s][0]<3.5*P: continue
                h,he=harm(x[s],y[s]/np.median(y[s]),P,T0,D,1.0*P)
                if np.all(np.isfinite(he)) and np.all(he>0): H.append(h*dil);HE.append(he*dil)
        m,e=wmean(H,HE); res.append((-1e6*m[2],1e6*e[2]))
    print(f"  {tic}: without {res[0][0]:.0f}+-{res[0][1]:.0f}, with {res[1][0]:.0f}+-{res[1][1]:.0f} -> recovered {res[1][0]-res[0][0]:.0f} of 600 ppm")
print('--- 14826370 sector 22'); R=pd.read_csv(B+'out/14826370_sectors.csv'); print(R[['sec','dprf','edprf','offE','offN','eE','eN','wE','wN','wcs_dx','wcs_dy','fitrms']].round(2).to_string(index=False))
