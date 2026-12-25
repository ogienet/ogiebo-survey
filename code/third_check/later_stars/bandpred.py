# predicted dip depth in each colour if the planet is on the seen star, and if the dip belongs to the best hidden star: what one simultaneous two-colour dip would show
import sys, io, contextlib; sys.path.insert(0,'/home/claude/skeptic3/code16'); from blend import *
J=pd.read_csv(O+'joint.csv'); BF=pd.read_csv(O+'base.csv').set_index('tic')
for tic in [int(a) for a in sys.argv[1:]]:
    P,T0,D=EP[tic]; g=GR.loc[tic]; E=EBV[tic]; tot=bands(g.phot_g_mean_mag,g.bp_rp); M,R=NOM[tic]; arA=(74.6*M*P**2)**(1/3)/R; b=BF.loc[tic]; lr=ldratio(TEFF[tic],(b.k,b.b,arA*np.exp(b.lna)),P); dT=b.dT
    print(f"{NAME[tic]} {tic}: planet on the seen star: "+' '.join(f"{x} {dT*lr[x]:.2f}" for x in ('zg','zr','zi','T')))
    q=J[(J.tic==tic)&(J.fT<.5)&(J.tot<9)]
    for r in q.itertuples():
        RB,TB,GB,xB=ms(r.MB); ap=bands(GB-5*np.log10(g.parallax/100),xB); fr={x:10**(-.4*(ap[x]+AB[x]*E-tot[x])) for x in AB}; k=r.Rc/9.731/RB; arB=(74.6*r.MB*P**2)**(1/3)/RB; l2=ldratio(TB,(min(k,1.),b.b,arB),P)
        print(f"   hidden {r.MB:.2f} Msun: share of light "+' '.join(f"{x} {100*fr[x]:.0f}%" for x in ('zg','zr','zi','T'))+" -> depth "+' '.join(f"{x} {dT*fr[x]/fr['T']*l2[x]:.2f}" for x in ('zg','zr','zi','T')))
