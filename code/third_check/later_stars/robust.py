# how solid is the hidden-star number? same fit with other apertures, other limb darkening, and leaving out one sector at a time. Writes nothing the main chain uses.
import sys, io, contextlib; sys.path.insert(0,'/home/claude/skeptic3/code16'); import blend as BL; from blend import *
from joint_f import lumpen
S2=pd.read_csv(O+'second_hidden.csv'); tic=int(sys.argv[1]); MS_=[float(x) for x in sys.argv[2].split(',')]; P,T0,D=EP[tic]; g=GR.loc[tic]; E=EBV[tic]; tot=bands(g.phot_g_mean_mag,g.bp_rp); M,R=NOM[tic]; arA=(74.6*M*P**2)**(1/3)/R; dT=pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]; k0=np.sqrt(dT/100)*.95; load0=BL.load; lcm0=BL.lcm; RI0=BL.RI
d0,l0=lumpen(tic,None)
def run(lab,uP=None,uH=None):
    def setu(u): BL.lcm=(lambda x,P,k,b,ar,ex,u_=u: lcm0(x,P,k,b,ar,ex,u=u_)) if u else lcm0
    F=BL.folded(tic); nd=sum(len(f[0]) for f in F); setu(uP); o=BL.fit(F,P,lambda k:arA,1.0,'pl',[(k0,b,0,0) for b in (.05,.5,.8)]); BL.lcm=lcm0; cA=2*o.cost; scl=max(1,cA/(nd-5)); gA=(o.x[0],o.x[1],arA*np.exp(o.x[2])); cc,n,_=colchi(tic,{b:1. for b in AB},1.,dT,geo=gA,teff=TEFF[tic]); out=[]
    for MB in MS_:
        RB,TB,GB,xB=ms(MB); ap=bands(GB-5*np.log10(g.parallax/100),xB); fr={b:10**(-.4*(ap[b]+AB[b]*E-tot[b])) for b in AB}; fT=fr['T']; kk=np.sqrt(dT/100/fT); arB=lambda k:(74.6*(MB+(0. if k*RB<.12 else np.interp(k*RB,MT[:,1],MT[:,0])))*P**2)**(1/3)/RB; dA,lA=lumpen(tic,MB)
        setu(uH); ob=BL.fit(F,P,arB,fT,'pl',[(min(kk,1.2),b,0,0) for b in (.05,.5,.8)]+[(min(kk*1.3,1.25),1.,0,0)]); BL.lcm=lcm0; ch,_,_=colchi(tic,fr,fT,dT,geo=(ob.x[0],ob.x[1],arB(ob.x[0])*np.exp(ob.x[2])),teff=TB); s=(2*ob.cost-cA)/scl; q=S2[(S2.tic==tic)&(abs(S2.MB-MB)<.001)]; x2=((q.s.iloc[0]-q.pred.iloc[0])/q.es.iloc[0])**2-(q.s.iloc[0]/q.es.iloc[0])**2 if len(q) else np.nan; out.append(f"{MB:.2f}: shape {s:+.1f}, all {s+ch-cc+lA-l0:+.1f}, with 2nd eclipse {s+ch-cc+lA-l0+x2:+.1f}")
    print(f"{lab:34s} "+' | '.join(out),flush=True)
print(tic,'standard aperture index',RI0(tic)); run('standard')
for ri,n in ((0,'1.0 px'),(1,'1.5 px'),(2,'2.0 px')): BL.RI=lambda t,ri=ri: ri; run('aperture '+n)
BL.RI=RI0
run('limb darkening by temperature',uP=next(v for T,v in BL._LD if TEFF[tic]>=T)['T'],uH=(.30,.28)); run('strong / weak limb darkening',uP=(.50,.15),uH=(.25,.25)); run('weak / strong limb darkening',uP=(.33,.24),uH=(.45,.16))
secs=[s['sec'] for s in load0(tic,ri=RI0(tic))]
for x in secs: BL.load=lambda *a,x=x,**k: [s for s in load0(*a,**k) if s['sec']!=x]; run(f'without sector {x}')
BL.load=load0
