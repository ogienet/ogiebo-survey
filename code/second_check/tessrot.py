# TESS out-of-transit variability per sector: LS on quadratic-detrended sector LC, reports strongest period <14 d and amplitude at P and 2P (dilution corrected)
import sys; sys.path.insert(0,'/home/claude/skeptic2/code')
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from astropy.timeseries import LombScargle
B='/home/claude/skeptic2/'; T=pd.read_csv(B+'targets_ref.csv'); sel=[int(a) for a in sys.argv[1:]] or list(T.tic)
for t in T[T.tic.isin(sel)].itertuples():
    P,T0,D=t.period_d,t.epoch_btjd,t.duration_h/24; L=np.load(f'{B}out/{t.tic}_lc.npy'); R=pd.read_csv(f'{B}out/{t.tic}_sectors.csv'); R=R[(R.edap<1)&(R.wcs_dx.abs()<0.35)&(R.wcs_dy.abs()<0.35)]
    o=[]
    for r in R.itertuples():
        l=L[L[:,2]==r.sec]; x,y=l[:,0],l[:,1]; k=np.abs(((x-T0+P/2)%P)-P/2)>0.6*D; x,y=x[k],y[k]; dil=r.dprf/r.dap
        z=(x-x.mean())/13; c=np.polyfit(z,y,2); y=y/np.polyval(c,z)-1; s=1.4826*np.median(np.abs(y)); q=np.abs(y)<5*s; x,y=x[q],y[q]*dil*100
        f=np.arange(1/14.,2.6,0.002); ls=LombScargle(x,y); p=ls.power(f); g=f[p.argmax()]; am=lambda g: np.sqrt((ls.model_parameters(g)[1:]**2).sum())
        o.append(f"S{r.sec}:{1/g:.2f}d({am(g):.2f}%)[P {am(1/P):.2f} 2P {am(0.5/P):.2f}]")
    print(f"TIC {t.tic} P={P:.3f} 2P={2*P:.3f}:",' '.join(o),flush=True)
