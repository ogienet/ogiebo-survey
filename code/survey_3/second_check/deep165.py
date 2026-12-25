# TIC 165223755: period alias, odd/even in all data sets, phase curve at 2P, rotation
import sys; sys.path.insert(0,'/home/claude/skeptic4/code')
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from astropy.timeseries import BoxLeastSquares, LombScargle
from tess import tpl
B='/home/claude/skeptic4/'; T=pd.read_csv(B+'targets_ref.csv'); tic=165223755; t=T[T.tic==tic].iloc[0]; P,T0,D=t.period_d,t.epoch_btjd,t.duration_h/24
L=np.load(f'{B}out/{tic}_lc.npy'); R=pd.read_csv(f'{B}out/{tic}_sectors.csv').set_index('sec')
print('P',P,'T0',T0)
from wotan import flatten
TT=[];YY=[];EE=[]
for s in (21,48):
    l=L[L[:,2]==s]; x,y=l[:,0],l[:,1]; dil=R.dprf[s]/R.dap[s]; y=1-(1-y)*dil
    print('sector',s,'dilution factor',round(dil,3),'cadence rms %',round(100*np.std(np.diff(y))/1.414,2))
    # raw variability
    for nm,xx,yy in (('raw',x,y),):
        k=np.abs(((xx-T0+P/2)%P)-P/2)>0.6*D; f=np.linspace(0.08,4,8000); ls=LombScargle(xx[k],yy[k]-np.median(yy[k]),nterms=1); p=ls.power(f); i=np.argsort(p)[::-1]; pk=[]
        for j in i:
            if all(abs(f[j]-g)>0.05 for g in pk): pk.append(f[j])
            if len(pk)==5: break
        print('  LS peaks (P d, power, semi-amp%):',[(round(1/g,3),round(float(ls.power(g)),3)) for g in pk])
    w=flatten(x,y,method='biweight',window_length=0.8,break_tolerance=0.5,edge_cutoff=0.1); ok=np.isfinite(w); TT.append(x[ok]);YY.append(w[ok]);EE.append(np.full(ok.sum(),1.4826*np.median(np.abs(w[ok]-1))))
    b=BoxLeastSquares(TT[-1],YY[-1],EE[-1]); g=np.exp(np.linspace(np.log(0.3),np.log(6),40000)); r=b.power(g,[0.04,0.065,0.1],oversample=5); i=np.argsort(r.power)[::-1]; pk=[]
    for j in i:
        if all(abs(g[j]/q-1)>0.01 for q in pk): pk.append(g[j])
        if len(pk)==6: break
    print('  BLS peaks:',[(round(q,4),round(float(r.power[np.argmin(np.abs(g-q))]),1),round(float(100*r.depth[np.argmin(np.abs(g-q))]),2)) for q in pk])
x=np.concatenate(TT);y=np.concatenate(YY);e=np.concatenate(EE)
n=np.round((x-T0)/P).astype(int); ph=(x-T0-n*P)*24
for nm,k in (('odd',n%2!=0),('even',n%2==0)):
    b=np.arange(-3,3.01,0.25); o=[]
    for a in b:
        q=k&(np.abs(ph-a)<0.125); o.append((a,100*(1-np.average(y[q],weights=1/e[q]**2)),100/np.sqrt((1/e[q]**2).sum())) if q.sum()>2 else (a,np.nan,np.nan))
    print(nm,'profile (h:dip%):',' '.join(f'{a:+.2f}:{v:.2f}({w:.2f})' for a,v,w in o))
# per event odd/even with template
E=pd.read_csv(f'{B}out/{tic}_events.csv'); 
for s in (21,48):
    q=E[(E.sec==s)&(E.k=='p')]; f=R.dprf[s]/R.dap[s]*100
    for par in (1,0):
        z=q[q.n%2==par]; w=1/z.e**2; print('  S',s,'odd' if par else 'even',len(z),'mean %.2f+-%.2f  median %.2f  scatter/err %.2f'%((w*z.d).sum()/w.sum()*f,f/np.sqrt(w.sum()),np.median(z.d)*f,np.std(z.d)/np.median(z.e)))
# phase curve at 2P in ZTF and TESS out of eclipse
P2=2*P
for nm in ('zr','zg','zi','Gg'):
    try: a=np.load(f'{B}out/{tic}_{nm}.npy')
    except Exception: print(nm,'none'); continue
    k=np.abs(((a[:,0]-T0+P/2)%P)-P/2)>0.6*D; q=a[k]; q=q[np.abs(q[:,1]-1)<0.08]; ph2=2*np.pi*(q[:,0]-T0)/P2; X=np.c_[np.ones(len(q)),np.cos(ph2),np.sin(ph2),np.cos(2*ph2),np.sin(2*ph2)]; w=1/np.std(q[:,1])**2; c=np.linalg.lstsq(X,q[:,1],rcond=None)[0]; er=np.sqrt(np.diag(np.linalg.inv(X.T@X)))*np.std(q[:,1]-X@c)
    print(nm,'n',len(q),'harmonics at 2P (cos1,sin1,cos2,sin2) ppm:',' '.join(f'{1e6*c[i]:.0f}+-{1e6*er[i]:.0f}' for i in range(1,5)))
    f=np.linspace(0.05,3,30000); p=LombScargle(q[:,0],q[:,1],q[:,2]).power(f); i=np.argsort(p)[::-1][:1]; print('   LS best period',1/f[i],p[i])
