# 73487492: is the 0.28" companion (G 19.27, same motion) the star that is eclipsed? its share of the light is known, so shape and colours decide
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from blend import *
tic=73487492; P,T0,D=EP[tic]; F=folded(tic); nd=sum(len(f[0]) for f in F); g=GR.loc[tic]; M,R=NOM[tic]; arA=(74.6*M*P**2)**(1/3)/R; dT=pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]; k0=np.sqrt(dT/100)*.95; tot=bands(g.phot_g_mean_mag,g.bp_rp)
o=fit(F,P,lambda k:arA,1.0,'pl',[(k0,b,0,0) for b in (.05,.5,.8)]); cA=2*o.cost; scl=max(1,cA/(nd-5)); cc,n,tA=colchi(tic,{b:1. for b in AB},1.,dT,geo=(o.x[0],o.x[1],arA*np.exp(o.x[2])),teff=TEFF[tic]); print(f"planet on the star: chi2 {cA:.0f}/{nd}; colours chi2 {cc:.1f}/{n} {tA}")
for x in (2.3,2.6,2.9):
    c=bands(19.27,x); fr={b:10**(-.4*(c[b]-tot[b])) for b in AB}
    for MB,RB in ((.23,.26),(.28,.30),(.33,.34)):
        for extra in (1.0,1.3):
            f2={b:v*extra for b,v in fr.items()}; fT=f2['T']; arB=lambda k:(74.6*(MB*1.6)*P**2)**(1/3)/RB; ob=fit(F,P,arB,fT,'pl',[(k,b,0,0) for k in (.8,.95,1.15) for b in (.05,.5)]); s=(2*ob.cost-cA)/scl; ch,_,tB=colchi(tic,f2,fT,dT)
            if x==2.6 or (MB==.28 and extra==1.0): print(f"   companion colour {x}, {MB:.2f} Msun, {100*fT:.1f}% of the star's TESS light{' (30% brighter than measured)' if extra>1 else ''}: must lose {dT/fT:.0f}%; dip shape {s:+.0f}, colours {ch-cc:+.0f}, together {s+ch-cc:+.0f}; predicted g {tB.split('zg:')[1].split()[0]} r {tB.split('zr:')[1].split()[0]}",flush=True)
