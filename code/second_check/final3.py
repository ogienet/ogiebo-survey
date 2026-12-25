import sys; sys.path.insert(0,'/home/claude/skeptic2/code')
import numpy as np, pandas as pd, warnings, os; warnings.filterwarnings('ignore')
from refine import oc
from tess import tpl
B='/home/claude/skeptic2/'; T=pd.read_csv(B+'targets_ref.csv'); G=pd.read_csv(B+'targets_all.csv').set_index('tic'); out=[]
for t in T.itertuples():
    P,T0,D=t.period_d,t.epoch_btjd,t.duration_h/24; R=pd.read_csv(f'{B}out/{t.tic}_sectors.csv'); R=R[(R.edap<1)&(R.wcs_dx.abs()<0.35)&(R.wcs_dy.abs()<0.35)]; L=np.load(f'{B}out/{t.tic}_lc.npy')
    o=oc(t.tic,P,T0,D,R,L); w=1/o[:,3]**2; chi=max(1,((o[:,2])**2*w).sum()/max(1,len(o)-2)); X=np.c_[np.ones(len(o)),o[:,1]]; C=np.linalg.inv((X*w[:,None]).T@X)*chi; eT,eP=np.sqrt(np.diag(C))
    # ZTF-only period scan (g+r) around my TESS period
    z=[np.load(f'{B}out/{t.tic}_{n}.npy') for n in ('zg','zr') if os.path.exists(f'{B}out/{t.tic}_{n}.npy')]; s=''
    if z:
        a=np.vstack(z); a=a[np.abs(a[:,1]-1)<0.12]; sig=1.4826*np.median(np.abs(a[:,1]-1)); y=1-a[:,1]
        dP=np.arange(-9e-5,9.01e-5,1.5e-6); best=[]
        for d in dP:
            m=tpl(((a[:,0]-T0+(P+d)/2)%(P+d))-(P+d)/2,D,0.6*D,30/86400.); mm=m-m.mean(); yy=y-y.mean(); A=(mm*yy).sum()/(mm*mm).sum(); best.append(np.sign(A)*A*A*(mm*mm).sum()/sig**2)
        best=np.array(best); i=best.argmax(); at0=best[np.argmin(np.abs(dP))]; gi=np.argmin(np.abs(dP-(G.period_d[t.tic]-P))) if abs(G.period_d[t.tic]-P)<9e-5 else 0
        s=f"ZTF-only: best dP={dP[i]*1e5:+.2f}e-5 d, S/N there {np.sqrt(max(best[i],0)):.1f}, at my P {np.sqrt(max(at0,0)):.1f}, at supplied P {np.sqrt(max(best[gi],0)):.1f}"
    print(f"{t.tic}  P={P:.7f}+-{eP:.7f}  T0={T0:.5f}+-{eT:.5f}  (supplied {G.period_d[t.tic]}, {G.epoch_btjd[t.tic]})  nsec={len(o)}  {s}",flush=True); out.append(dict(tic=t.tic,period_d=P,e_period_d=eP,epoch_btjd=T0,e_epoch_d=eT,nsec=len(o)))
pd.DataFrame(out).to_csv(B+'out/ephemerides_skeptic.csv',index=False)
