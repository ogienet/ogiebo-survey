import sys, io, contextlib; sys.path.insert(0,'/home/claude/skeptic3/code'); from blend import *
with contextlib.redirect_stdout(io.StringIO()): from joint import lumpen
print('--- 149395591 neighbour share of light, dG 3.77 (G 19.79) and 3.99 (G 20.02)')
g=GR.loc[149395591]; t=bands(g.phot_g_mean_mag,g.bp_rp)
for G in (19.794,20.02):
    for x in (2.4,2.7,3.0,3.6):
        b=bands(G,x); f={k:10**(-.4*(b[k]-t[k])) for k in b}; f={k:v/(1+v) for k,v in f.items()}; print(G,'BP-RP',x,{k:round(100*v,2) for k,v in f.items()},'needs in TESS %.0f%%'%(3.40/f['T']))
print('--- min twin dchi2'); B=pd.read_csv(O+'blend.csv'); print(B.groupby('tic').twin.min())
print('--- predicted g and z-ish depths for hidden stars; totals without the g points')
J=pd.read_csv(O+'joint.csv'); C=pd.read_csv(O+'color.csv')
for tic in (155011790,171426934,149395591):
    g=GR.loc[tic]; E=EBV[tic]; tot=bands(g.phot_g_mean_mag,g.bp_rp); dT=pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]; c=C[(C.tic==tic)&(C.band=='zg')].iloc[0]
    for r in J[J.tic==tic].itertuples():
        if r.tot>40: continue
        RB,TB,GB,xB=ms(r.MB); ap=bands(GB-5*np.log10(g.parallax/100),xB); fr={b:10**(-.4*(ap[b]+AB[b]*E-tot[b])) for b in AB}; pg=dT*fr['zg']/fr['T']; pi=dT*fr['zi']/fr['T']; dg=((c.d-pg)/c.e)**2-((c.d-dT)/c.e)**2; print(tic,f"B {r.MB:.2f}: g {pg:.2f}% r {dT*fr['zr']/fr['T']:.2f}% i {pi:.2f}%  total {r.tot:+.1f}, without g {r.tot-dg:+.1f}")
print('--- chance of an unrelated star within 0.3 arcsec bright enough to make the dip')
N=pd.read_csv('/home/claude/skeptic2/gaia/neighbours.csv')
for tic in EP:
    q=N[N.tic==tic]; R=q.sep.max(); d=pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]/100; lim=GR.loc[tic].phot_g_mean_mag-2.5*np.log10(d/.5); n=((q.sep>3)&(q.phot_g_mean_mag<lim)).sum(); print(tic,f"radius {R:.0f}\" n={n} G<{lim:.1f}: expected within 0.3\" {n/R**2*.09:.1e}")
