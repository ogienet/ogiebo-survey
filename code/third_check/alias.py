import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from lc import *
# period aliases, two ways: (a) template fit with free epoch at every alias (b) depth at the phases that each alias predicts or forbids
def chi_of(S,P,T0,D,sh):
    E,d0=events(0,S,P,T0,D,sh); E=E[(E.fI>=.7)&(E.fL>=.4)&(E.fR>=.4)&np.isfinite(E.A)]; return E,d0
def boxls(t,y,w,P,D,nb=None):
    # weighted box least squares over epoch at one period, step D/6
    ph=(t%P); st=D/6; n=int(np.ceil(P/st)); i=(ph/P*n).astype(int)%n; sw=np.bincount(i,w,n); swy=np.bincount(i,w*y,n); k=6; c=lambda a: np.convolve(np.r_[a,a[:k-1]],np.ones(k),'valid')
    a=c(sw); b=c(swy); W=sw.sum(); Y=swy.sum(); d=b/np.maximum(a,1e-9)-(Y-b)/np.maximum(W-a,1e-9); sn=-d*np.sqrt(a*(W-a)/W); j=sn.argmax(); return sn[j],-d[j]*100,((j+k/2)/n*P)%P
for tic in EP:
    P,T0,D=EP[tic]; print(f"\nTIC {tic} P={P}")
    # mask dips at every alias phase of the detrending so nothing is absorbed: mask at multiples of P/6 is too much; use a mask-free long window instead
    S=load(tic,hw=0.55,mask=0.62); E,d0=chi_of(S,P,T0,D,SH[tic]); m=wm(E.A,E.e); base=(E.A**2/E.e**2).sum()-((E.A-m[0])**2/E.e**2).sum(); print(f"   true P: dchi2 against flat {base:.0f} from {len(E)} events, depth {m[0]:.3f}+-{m[1]:.3f}")
    out=[]
    for nm,off in (('1/4',.25),('1/3',1/3),('1/2',.5),('2/3',2/3),('3/4',.75)):
        # own mask at that phase so that a dip there is not absorbed by the trend
        S2=load(tic,extra_mask=lambda t:np.abs(phase(t,P,T0+off*P))<0.62*D/24); e,_=events(tic,S2,P,T0,D,SH[tic],phoff=off); e=e[(e.fI>=.75)&(e.fL>=.5)&(e.fR>=.5)&np.isfinite(e.A)]; a=wm(e.A,e.e); out.append(f"phase {nm}: {a[0]:+.3f}+-{a[1]*max(1,np.sqrt(a[2]/max(1,a[3]))):.3f}")
    print('   '+' | '.join(out))
    g=E.copy(); 
    for k,lab in ((2,'2P'),(3,'3P')):
        s=[wm(g.A[g.n%k==j],g.e[g.n%k==j]) for j in range(k)]; print(f"   {lab}: depths by residue",' '.join(f"{a[0]:.3f}+-{a[1]:.3f}" for a in s),f" chi2 for equal depth {sum(((a[0]-m[0])/a[1])**2 for a in s):.1f}/{k-1}")
    # box search with free epoch in a fine grid at each alias
    t=np.concatenate([s['t'] for s in S]); y=np.concatenate([s['y'] for s in S]); w=np.concatenate([np.full(len(s['t']),1/s['sig']**2) for s in S]); y=np.clip(y,-0.2,0.2); span=t.max()-t.min(); r=[]
    for nm,f in (('P',1),('P/2',.5),('2P',2),('2P/3',2/3),('3P/2',1.5),('P/3',1/3),('3P',3)):
        Pc=P*f; dp=0.15*(D/24)*Pc/span; grid=Pc+np.arange(-8,9)*dp; b=max((boxls(t,y,w,p,D/24)+(p,) for p in grid),key=lambda q:q[0]); r.append((nm,b[0],b[1],b[3]))
    print('   box S/N with free epoch: '+' '.join(f"{a}:{b:.1f}({c:.2f}%)" for a,b,c,_ in r))
    # wide blind search: is P the best period anywhere between 0.5 and 13 d?
    fr=np.arange(1/13.,1/0.5,0.12*(D/24)/span/1.0*1.0) if False else None
