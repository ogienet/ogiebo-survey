import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from lc import *; import blend as BL
# late-type stars: mass, radius (5 Gyr models +3%), absolute T magnitude
Mm=np.array([.075,.08,.085,.09,.10,.11,.13,.15,.17,.20,.25,.30,.40,.50,.60]); Rr=np.array([.097,.103,.108,.114,.126,.137,.159,.179,.198,.224,.267,.31,.385,.48,.58]); MTm=np.array([15.9,14.9,14.3,13.75,13.05,12.75,12.25,11.85,11.5,11.05,10.45,9.95,9.05,8.25,7.3])
J=pd.read_csv(O+'joint.csv'); BF=pd.read_csv(O+'base.csv').set_index('tic'); SO=[]; S1_=[]
for tic in EP:
    P,T0,D=EP[tic]; ri=BL.RI(tic)
    S=load(tic,ri=ri,extra_mask=lambda t:np.abs(phase(t,P,T0+.5*P))<.62*D/24); e,_=events(tic,S,P,T0,D,SH[tic],phoff=.5); e=e[(e.fI>=.75)&(e.fL>=.5)&(e.fR>=.5)&np.isfinite(e.A)]; a=wm(e.A,e.e); s,es=a[0],a[1]*max(1,np.sqrt(a[2]/a[3])); med=np.median(e.A); bs=[np.average(q.A,weights=1/q.e**2) for q in (e.sample(frac=1,replace=True,random_state=i) for i in range(300))]; es=max(es,np.std(bs))
    g=BL.GR.loc[tic]; E=BL.EBV[tic]; T=BL.bands(g.phot_g_mean_mag,g.bp_rp)['T']; MT0=T+5*np.log10(g.parallax/100)-1.85*E; M,R=BL.NOM[tic]
    L=np.load(f'{O}rvL_{tic}.npz'); from rv import lnK,V; j=L['L'].sum(0).argmax(); K=np.arange(-60,151,3.); G=np.arange(V[j]-48,V[j]+49,4.); Z=lnK(L['T'],L['L'],P,T0,K,G); pk=np.log(np.exp(Z-Z.max()).sum(1)); pk-=pk[K>=0].max()
    print(f"\n{NAME[tic]} TIC {tic}: phase-0.5 depth {s:+.3f}+-{es:.3f}% (n={len(e)}); total M_T {MT0:.2f}")
    Rp=float(BF.loc[tic].k*R*9.731)
    ms_=np.interp(Rp/9.731,Rr,Mm); line=[]
    for m in (.08,ms_,.10,.12):
        d=100*10**(-.4*(np.interp(m,Mm,MTm)-MT0)); d=100*(d/100)/(1+d/100); kk=28.4329e-3*m*1047.6*(M+m)**(-2/3)*(P/365.25)**(-1/3); dl=((s-d)/es)**2/2-(s/es)**2/2; S1_.append((tic,m,d,s,es,kk,-np.interp(kk,K,pk),2*dl,m==ms_,Rp)); line.append(f"{m:.3f} Msun (R {np.interp(m,Mm,Rr)*9.731:.2f} RJ): second eclipse {d:.3f}% -> {(d-s)/es:.1f} sig; K {kk:.0f} km/s -> dlnL_RV {-np.interp(kk,K,pk):.1f}")
    print('   small STAR on the seen star. Same size as the dip needs = second entry:\n      '+'\n      '.join(line))
    q=J[(J.tic==tic)&(J.tot<16)]
    for r in q.itertuples():
        mc=np.interp(r.Rc/9.731,Rr,Mm); d=100*10**(-.4*(np.interp(mc,Mm,MTm)-MT0)); RB,TB,_,_=BL.ms(r.MB); ar=(74.6*r.MB*P**2)**(1/3)/RB; SO.append((tic,r.MB,r.fT,r.Rc,mc,d,s,es,r.tot,r.tot+((s-d)/es)**2-(s/es)**2,TB/np.sqrt(2*ar))); print(f"   hidden {r.MB:.2f} Msun: hider {r.Rc:.2f} RJ = {mc:.3f} Msun star if stellar -> second eclipse {d:.3f}% ({(d-s)/es:.1f} sig); dchi2 so far {r.tot:+.1f}, with second eclipse {r.tot+((s-d)/es)**2-(s/es)**2:+.1f}; as a planet its Teq would be {TB/np.sqrt(2*ar):.0f} K")

pd.DataFrame(SO,columns=['tic','MB','fT','Rc','mc','pred','s','es','tot','tot2','Teq']).to_csv(O+'second_hidden.csv',index=False); pd.DataFrame(S1_,columns=['tic','m','pred','s','es','K','dlnRV','dchi2sec','samesize','Rp']).to_csv(O+'second_small.csv',index=False)
