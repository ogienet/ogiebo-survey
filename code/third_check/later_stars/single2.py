# every dip, all 23 stars, one rule; plus: how many low dips chance predicts, and the largest share of missing dips the data allow
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); import lc; from lc import *
from scipy.stats import chi2,norm; from cfg16 import _T
ALL=[];TAB=[]; o=open(O+'single2.log','w')
def pr(*a): print(*a); print(*a,file=o,flush=True)
import os
E16=dict(EP); H=dict(SH)
if os.environ.get('SKSET') is None: E16.update(EP7); H.update(SH7)
def full(E): return (E.fI>=0.75)&(E.fL>=0.5)&(E.fR>=0.5)&np.isfinite(E.A)
for tic in E16:
    P,T0,D=E16[tic]; nm=NAME.get(tic,'new'); 
    lc.BGX=1e9; E0,d0=events(tic,load(tic),P,T0,D,H[tic]); lc.BGX=3.0; S=load(tic); E,d0=events(tic,S,P,T0,D,H[tic]); E['full']=full(E); E0['full']=full(E0); U=E[E.full].copy(); m,em,c,dof=wm(U.A,U.e)
    k0=set(zip(E0[E0.full].sec,E0[E0.full].n)); k1=set(zip(U.sec,U.n)); dr=E0[E0.full&~E0.apply(lambda r:(r.sec,r.n) in k1,axis=1)]; md=wm(dr.A,dr.e) if len(dr) else (np.nan,np.nan)
    z=U.A/U.e; zm=(U.A-m)/U.e; exp2=norm.cdf(2-m/U.e).sum(); 
    f=np.linspace(0,.6,601); a=norm.pdf((U.A.values-m)/U.e.values); b=norm.pdf(U.A.values/U.e.values); L=np.array([np.log((1-x)*a+x*b+1e-12).sum() for x in f]); L-=L.max(); w=np.exp(L); cw=np.cumsum(w)/w.sum(); f95=f[np.searchsorted(cw,.95)]; fb=f[L.argmax()]
    span=len(E[(E.fI>0)|(E.fL>0)|(E.fR>0)]); TAB.append(dict(tic=tic,name=nm,nsec=len(S),span=span,n=len(U),n3=int((z>3).sum()),n23=int(((z>2)&(z<=3)).sum()),n2=int((z<=2).sum()),exp2=exp2,m=m,em=em,chi=c,dof=dof,p=chi2.sf(c,dof),fbest=fb,f95=f95,ndrop=len(dr),mdrop=md[0],edrop=md[1],snr=np.median(z)))
    pr(f"{nm} TIC {tic}: sectors {len(S)}; dips with enough clean data {len(U)} (dropped for scattered light {len(dr)}, their mean {md[0]:.2f}+-{md[1]:.2f}); depth {m:.3f}+-{em:.3f}; >3s {int((z>3).sum())}, 2-3s {int(((z>2)&(z<=3)).sum())}, <2s {int((z<=2).sum())} (chance predicts {exp2:.1f}); chi2 {c:.0f}/{dof} p={chi2.sf(c,dof):.3f}; missing share best {100*fb:.1f}%, <{100*f95:.1f}% (95%)")
    q=U[np.abs(zm)>3.0]; 
    if len(q): pr('     beyond 3 sigma: '+' '.join(f"S{r.sec}n{r.n}@{r.tc:.2f}:{r.A:.2f}({r.e:.2f};{(r.A-m)/r.e:+.1f})" for r in q.itertuples()))
    ALL.append(E)
pd.concat(ALL).to_csv(O+'events2.csv',index=False); T=pd.DataFrame(TAB); T.to_csv(O+'single2.csv',index=False); print('\nall events',T.n.sum(),'beyond 3 sigma expected',round(T.n.sum()*.0027,1))
