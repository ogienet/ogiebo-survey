# one mid-transit time per TESS sector, then a weighted straight-line ephemeris
import numpy as np, pandas as pd, pickle, sys, glob, re; from gauntlet import flux; from vetlib import ph; import ffi
R=pd.read_csv('work/final_pkg.csv').set_index('tic'); F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); out=[]; allT=[]
for t in [int(x) for x in sys.argv[1:]]:
    r=R.loc[t]; f=F.loc[t]; q=pickle.load(open(f'work/final_{t}.pkl','rb')); dt,b,lr,k,Dl=q['best']; U=q['U']; P0=r.P; T0=r.T0; a=(np.exp(lr)*(P0*86400)**2*6.674e-8/(3*np.pi))**(1/3); win=q['win']; X=[];Y=[];S=[]
    for fn in sorted(glob.glob(f'tpf/{t}_s*.fits')):
        s=int(re.search(r'_s(\d+)',fn).group(1))
        try: p=ffi.phot(fn,f.ra,f.dec,P0,T0,max(r.T14h/24,0.05))
        except Exception: continue
        if p is None or len(p['t'])<200 or p['s']>0.12: continue
        cad=p['cad']; ss=11 if cad>.015 else (5 if cad>.005 else 3); x=ph(p['t'],P0,T0); g=np.arange(-0.03,0.0301,0.001); 
        z=np.abs(x)<win+0.03; xz,yz=x[z],p['y'][z]; w=1/p['s']**2; c=[]
        for d in g: m=flux(xz-d,P0,b,a,k,U['T'],cad,ss); A=np.vstack([m,np.ones(len(m))]).T; co,_,_,_=np.linalg.lstsq(A,yz,rcond=None); c.append(w*((yz-A@co)**2).sum())
        c=np.array(c); i=c.argmin()
        if i<2 or i>len(g)-3: continue
        j=np.where(c<c[i]+6)[0]; j=j[(j>=i-6)&(j<=i+6)]; 
        if len(j)<3: j=np.arange(i-1,i+2)
        pp=np.polyfit(g[j],c[j],2)
        if pp[0]<=0: continue
        e=1/np.sqrt(pp[0]); tc=-pp[1]/2/pp[0]; E=int(round((np.median(p['t'])-T0)/P0)); X.append(E);Y.append(T0+E*P0+tc);S.append(e); allT.append(dict(tic=t,sector=s,epoch=E,T=Y[-1],e=e))
    X=np.array(X);Y=np.array(Y);S=np.array(S); W=1/S**2; Ec=int(round((X*W).sum()/W.sum())); A=np.vstack([np.ones(len(X)),X-Ec]).T; C=np.linalg.inv((A*W[:,None]).T@A); co=C@((A*W[:,None]).T@Y); ch=(((Y-A@co)/S)**2).sum(); nu=max(1,len(X)-2); f_=max(1,np.sqrt(ch/nu)) if len(X)>2 else 1
    out.append(dict(tic=t,P=co[1],eP=np.sqrt(C[1,1])*f_,Tc=co[0],eTc=np.sqrt(C[0,0])*f_,n=len(X),chi2=ch)); print(f"{t} n={len(X)} P={co[1]:.7f} +- {np.sqrt(C[1,1])*f_:.7f}  Tc={co[0]:.5f} +- {np.sqrt(C[0,0])*f_:.5f}  chi2/nu={ch:.1f}/{len(X)-2}  (joint fit P {P0:.7f})",flush=True)
import os; sfx=os.environ.get('SFX',''); pd.DataFrame(out).to_csv(f'work/ephem{sfx}.csv',index=False); pd.DataFrame(allT).to_csv(f'work/ttimes{sfx}.csv',index=False)
