import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from lc import *
from scipy.stats import chi2
pd.set_option('display.width',250); ALL=[]
for tic in EP:
    P,T0,D=EP[tic]; S=load(tic); E,d0=events(tic,S,P,T0,D,SH[tic]); 
    E['full']=(E.fI>=0.75)&(E.fL>=0.5)&(E.fR>=0.5)&np.isfinite(E.A); E['part']=~E.full&(E.fI>=0.35)&((E.fL>=0.3)|(E.fR>=0.3))&np.isfinite(E.A)
    U=E[E.full]; m,em,c,dof=wm(U.A,U.e); E['z0']=E.A/E.e; E['zm']=(E.A-m)/E.e; U=E[E.full]
    miss=U[(U.z0<2)&(U.zm<-2.5)]; odd_=U[np.abs(U.zm)>3]
    s5,_=events(tic,S,P,T0,D,SH[tic],phoff=0.5); s5=s5[(s5.fI>=0.75)&(s5.fL>=.5)&(s5.fR>=.5)]; ms,es,cs,ds=wm(s5.A,s5.e)
    print(f"\n=== {NAME[tic]} TIC {tic}: predicted in span {len(E[(E.fI>0)|(E.fL>0)])}, enough data {len(U)}, partial {int(E.part.sum())} | mean depth {m:.3f}+-{em:.3f}% chi2 {c:.1f}/{dof} p={chi2.sf(c,dof):.3f} | dips seen >3sig {int((U.z0>3).sum())}, 2-3sig {int(((U.z0>2)&(U.z0<=3)).sum())}, <2sig {int((U.z0<=2).sum())} | median event S/N {U.z0.median():.1f} | phase 0.5: {ms:.3f}+-{es:.3f}% chi2 {cs:.0f}/{ds}")
    for sec,u in U.groupby('sec'): print(f"  S{sec:<3} n={len(u):<3} mean {wm(u.A,u.e)[0]:.2f}+-{wm(u.A,u.e)[1]:.2f}  infl {u.infl.iloc[0]:.2f} :",' '.join(f"{int(a)}:{b:.2f}({c:.2f}){'*' if abs(z)>3 else ''}{'!' if q<2 else ''}" for a,b,c,z,q in zip(u.n,u.A,u.e,u.zm,u.z0)))
    p=E[E.part]; 
    if len(p): print('  partial:',' '.join(f"S{int(s)}n{int(n)}:{a:.2f}({e:.2f};cov{f:.1f}/{l:.1f}/{r:.1f})" for s,n,a,e,f,l,r in zip(p.sec,p.n,p.A,p.e,p.fI,p.fL,p.fR)))
    if len(odd_): print('  outliers >3 sigma from mean:',odd_[['sec','n','tc','A','e','zm','fI','fL','fR']].round(2).to_string(index=False))
    if len(miss): print('  MISSING candidates:',miss[['sec','n','tc','A','e','zm']].round(2).to_string(index=False))
    ALL.append(E)
pd.concat(ALL).to_csv(O+'events.csv',index=False)
