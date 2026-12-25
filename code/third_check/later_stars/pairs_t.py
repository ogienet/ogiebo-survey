# Gaia hours-apart depths again, with the timing error of my own TESS ephemeris carried through (needs ephem.csv from timing.py); overwrites pairs.csv, old values kept in pairs_notiming.csv
import sys, os; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from lc import model, SH, EP; from pairs import pairs, load_g
if os.path.exists(O+'pairs.csv') and not os.path.exists(O+'pairs_notiming.csv'): os.rename(O+'pairs.csv',O+'pairs_notiming.csv')
EF=pd.read_csv(O+'ephem.csv').set_index('tic'); rows=[]
OUT=dict(g=(.003,6.),bp=(.03,30.),rp=(.08,30.))   # outlier rate and size (%), measured outside the dips of all 39 stars (checks/outrate.py)
for tic in EP:
    P,T0,D=EP[tic]; k,b,ar=SH[tic]; g=load_g(tic); d0=100*model(np.array([0.]),P,k,b,ar,1e-5)[0]; txt=[]
    if tic in EF.index: f=EF.loc[tic]; Z=np.random.default_rng(3).multivariate_normal([f.c0,f.c1],[[f.v00,f.v01],[f.v01,f.v11]],400)
    else: Z=None
    for bd in ('g','bp','rp'):
        r=pairs(tic,bd,g)
        if r is None: continue
        L=r[5]
        if Z is None: rows.append((tic,bd,np.nan,np.nan,len(L),d0)); continue
        n=np.round((L[:,0]-T0)/P); fr=np.array([[model(np.array([p/24-(z[0]+z[1]*q)]),P,k,b,ar,45/86400.)[0]*100/d0 for p,q in zip(L[:,1],n)] for z in Z]); A=np.arange(-6,14,.02)
        eps,wd=OUT[bd]; ll=np.array([np.log((1-eps)/L[:,3][:,None]*np.exp(-.5*((L[:,2][:,None]-np.outer(f_,A))/L[:,3][:,None])**2)+eps/wd*np.exp(-.5*((L[:,2][:,None]-np.outer(f_,A))/wd)**2)).sum(0) for f_ in fr]); m=ll.max(); w=np.exp(ll-m).mean(0); w/=w.sum(); cw=np.cumsum(w); q16,mu,q84=[float(np.interp(x,cw,A)) for x in (.16,.5,.84)]; sd=max((q84-q16)/2,.03)   # central 68% range: the variance would be dominated by the rare-outlier tail
        rows.append((tic,bd,mu,sd,len(L),d0)); txt.append(f"{bd.upper()} {mu:.2f}+-{sd:.2f} (was {r[0]:.2f}+-{r[1]:.2f}, n={len(L)})")
    print(f"{NAME[tic]} {tic}: planet expects {d0:.2f} | "+(' ; '.join(txt) if txt else 'no Gaia passage in the dip'),flush=True)
pd.DataFrame(rows,columns=['tic','band','A','eA','n','exp']).dropna().to_csv(O+'pairs.csv',index=False)
