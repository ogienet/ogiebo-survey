# hidden star again on a 0.01 Msun grid around every mass that scored below 25 on the 0.05 grid; hidden = under half the light. Same shape + colour + brightness + second eclipse as joint.py / second.py
import sys; sys.path.insert(0,'/home/claude/skeptic39/code'); import blend as BL; from blend import *; from joint_f import lumpen
Mm=np.array([.075,.08,.085,.09,.10,.11,.13,.15,.17,.20,.25,.30,.40,.50,.60]); Rr=np.array([.097,.103,.108,.114,.126,.137,.159,.179,.198,.224,.267,.31,.385,.48,.58]); MTm=np.array([15.9,14.9,14.3,13.75,13.05,12.75,12.25,11.85,11.5,11.05,10.45,9.95,9.05,8.25,7.3])
J=pd.read_csv(O+'joint.csv'); S1=pd.read_csv(O+'second_small.csv').groupby('tic').first(); rows=[]
for tic in ([int(a) for a in sys.argv[1:]] or EP):
    P,T0,D=EP[tic]; F=folded(tic); nd=sum(len(f[0]) for f in F); g=GR.loc[tic]; E=EBV[tic]; tot=bands(g.phot_g_mean_mag,g.bp_rp); M,R=NOM[tic]; arA=(74.6*M*P**2)**(1/3)/R; dT=pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]; k0=np.sqrt(dT/100)*.95
    o=fit(F,P,lambda k:arA,1.0,'pl',[(k0,b,0,0) for b in (.05,.5,.8)]); cA=2*o.cost; scl=max(1,cA/(nd-5)); cc,_,_=colchi(tic,{b:1. for b in AB},1.,dT,geo=(o.x[0],o.x[1],arA*np.exp(o.x[2])),teff=TEFF[tic]); d0,l0=lumpen(tic,None); MT0=tot['T']+5*np.log10(g.parallax/100)-1.85*E; s,es=S1.loc[tic].s,S1.loc[tic].es
    j=pd.DataFrame(dict(MB=np.arange(.4,M+.001,.05),fT=.3,tot=1.))
    if not len(j): print(f"{NAME[tic]} {tic}: no hidden star fits the brightness on the 0.05 grid",flush=True); continue
    q=j[j.tot<25]; q=q if len(q) else j.nsmallest(1,'tot'); got=[]
    for MB in np.round(np.arange(q.MB.min()-.05,min(q.MB.max()+.05,M)+.001,.01),2):
        RB,TB,GB,xB=ms(MB); ap=bands(GB-5*np.log10(g.parallax/100),xB); fr={b:10**(-.4*(ap[b]+AB[b]*E-tot[b])) for b in AB}; fT=fr['T']
        if fT>=.5 or dT/100/fT>1: continue
        lA,l0=0.,0.
        if not np.isfinite(lA): continue
        kk=np.sqrt(dT/100/fT); arB=lambda k:(74.6*(MB+(0. if k*RB<.12 else np.interp(k*RB,MT[:,1],MT[:,0])))*P**2)**(1/3)/RB; ob=fit(F,P,arB,fT,'pl',[(min(kk,1.2),b,0,0) for b in (.05,.5,.8)]+[(min(kk*1.3,1.25),1.,0,0)]); ch,_,_=colchi(tic,fr,fT,dT,geo=(ob.x[0],ob.x[1],arB(ob.x[0])*np.exp(ob.x[2])),teff=TB); sh=(2*ob.cost-cA)/scl; t=sh+ch-cc+lA-l0; Rc=ob.x[0]*RB*9.731; mc=np.interp(Rc/9.731,Rr,Mm); pr=100*10**(-.4*(np.interp(mc,Mm,MTm)-MT0)); t2=t+((s-pr)/es)**2-(s/es)**2; got.append((tic,MB,fT,Rc,mc,sh,ch-cc,lA-l0,t,pr,t2)); rows.append(got[-1])
    a=min(got,key=lambda r:r[8]); b=min(got,key=lambda r:r[10]); G=j[j.fT<.5]; ok=[r for r in got if r[8]<9]; ok2=[r for r in got if r[8]<9 and r[10]<9] 
    print(f"{NAME[tic]} {tic}: 0.05 grid best dip {G.tot.min():+.1f} | 0.01 grid: dip {a[8]:+.1f} at {a[1]:.2f} Msun ({100*a[2]:.0f}% of light); with second eclipse {b[10]:+.1f} at {b[1]:.2f} ({100*b[2]:.0f}%, hider {b[3]:.2f} RJ, needs {b[9]:.3f}%, seen {s:+.3f}+-{es:.3f}) | dip alone <9: "+(f"{ok[0][1]:.2f}-{ok[-1][1]:.2f}" if ok else 'none')+" | pair of stars allowed: "+(f"{ok2[0][1]:.2f}-{ok2[-1][1]:.2f}" if ok2 else 'none'),flush=True)
    pd.DataFrame(rows,columns=['tic','MB','fT','Rc','mc','shape','col','lum','tot','pred','tot2']).to_csv(O+'fine_nolum.csv',index=False)
