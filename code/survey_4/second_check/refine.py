# refine P,T0 from per-sector mid-times (my own TESS light curves); writes targets_ref.csv
import sys, numpy as np, pandas as pd, os
sys.path.insert(0,'/home/claude/skeptic8/code')
from phys import fold,B
from tess import tpl
def oc(tic,P,T0,dur,R,L):
    O=[]
    for r in R.itertuples():
        l=L[L[:,2]==r.sec]; x,yy,ss,n=fold(l[:,0],l[:,1],P,T0,dur,max(2.4*dur,0.18)); exp=r.cad_s/86400
        if not len(x): continue
        sh=np.linspace(-0.05,0.05,101); c2=[]
        for q in sh:
            m=tpl(x-q,dur,0.6*dur,exp); a=(m*(1-yy)/ss**2).sum()/(m*m/ss**2).sum(); c2.append((((1-yy)-a*m)**2/ss**2).sum())
        c2=np.array(c2); i=int(np.clip(c2.argmin(),4,96)); p=np.polyfit(sh[i-4:i+5],c2[i-4:i+5],2)
        q=-p[1]/2/p[0] if p[0]>0 else sh[i]; q=np.clip(q,sh[i]-0.004,sh[i]+0.004); de=1/np.sqrt(max(p[0],1)); O.append((r.sec,np.median(n),q,min(max(de,0.0005),0.03)))
    return np.array(O)
if __name__=='__main__':
    T=pd.read_csv(B+'targets_all.csv'); sel=[int(a) for a in sys.argv[1:]] or list(T.tic)
    f=B+'targets_ref.csv'; ref=pd.read_csv(f) if os.path.exists(f) else T.copy()
    for t in T[T.tic.isin(sel)].itertuples():
        R=pd.read_csv(f'{B}out/{t.tic}_sectors.csv'); R=R[(R.edap<1)&(R.wcs_dx.abs()<0.35)&(R.wcs_dy.abs()<0.35)]; L=np.load(f'{B}out/{t.tic}_lc.npy'); P,T0,dur=t.period_d,t.epoch_btjd,t.duration_h/24
        o0=oc(t.tic,P,T0,dur,R,L)
        for it in range(3):
            o=oc(t.tic,P,T0,dur,R,L); n0=np.average(o[:,1],weights=1/o[:,3]**2)
            if len(o)>1:
                c,cv=np.polyfit(o[:,1]-n0,o[:,2],1,w=1/o[:,3],cov='unscaled'); P+=c[0]; T0+=c[1]-c[0]*n0; eP=np.sqrt(cv[0,0]); eT=np.sqrt(cv[1,1])
            else: T0+=o[0,2]; eP=np.nan; eT=o[0,3]
        o=oc(t.tic,P,T0,dur,R,L); chi=((o[:,2]/o[:,3])**2).sum()/max(1,len(o)-2)
        w=1/o0[:,3]**2; chi0=(w*(o0[:,2]-(w*o0[:,2]).sum()/w.sum())**2).sum()/max(1,len(o0)-1)
        print(f"TIC {t.tic} given P={t.period_d:.7f} -> mine {P:.7f}+-{eP:.7f}  dP={(P-t.period_d)*86400:+.2f}s ({(P-t.period_d)/eP:+.1f} sig)  T0 {t.epoch_btjd:.5f}->{T0:.5f}  O-C chi2r {chi0:.1f}->{chi:.1f}  drift by BTJD -900 (Gaia mid): {(-900-t.epoch_btjd)/t.period_d*(P-t.period_d)*1440+ (T0-t.epoch_btjd)*1440:+.0f} min, at BTJD 3400: {(3400-t.epoch_btjd)/t.period_d*(P-t.period_d)*1440+(T0-t.epoch_btjd)*1440:+.0f} min; residuals(min):",' '.join(f'{int(a[0])}:{a[2]*1440:+.1f}' for a in o))
        if not (ref.tic==t.tic).any(): ref=pd.concat([ref,T[T.tic==t.tic]])
        ref.loc[ref.tic==t.tic,['period_d','epoch_btjd']]=[P,T0]; ref.loc[ref.tic==t.tic,'eP']=eP
    ref.to_csv(f,index=False)
