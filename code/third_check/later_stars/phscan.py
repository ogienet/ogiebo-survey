# depth of the same template at every phase of the orbit: is phase 0.5 special?  three trend windows, two apertures; also per sector at 0.5
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from lc import *
for tic in [int(a) for a in sys.argv[1:]]:
    P,T0,D=EP[tic]; print(f"\n{NAME[tic]} {tic}")
    phs=[p for p in np.arange(.10,.901,.04)]; 
    for ri,hw in ((0,.55),(1,.55),(0,.40),(0,.80)):
        V=[];E_=[]
        for p in phs+[.5]:
            S=load(tic,ri=ri,hw=hw,extra_mask=lambda t:np.abs(phase(t,P,T0+p*P))<.62*D/24); e,_=events(tic,S,P,T0,D,SH[tic],phoff=p); e=e[(e.fI>=.75)&(e.fL>=.5)&(e.fR>=.5)&np.isfinite(e.A)]; a=wm(e.A,e.e); V.append(a[0]); E_.append(a[1]*max(1,np.sqrt(a[2]/max(1,a[3]))))
            if p==.5 and p is phs[-1]: pass
        V=np.array(V);E_=np.array(E_); far=np.array([abs(p-.5)>.07 for p in phs]); nul=V[:-1][far]; s=np.std(nul); print(f"  aperture {[1.0,1.5][ri]} px, window {hw}: phase 0.5 {V[-1]:+.3f}+-{E_[-1]:.3f}; other {far.sum()} phases mean {nul.mean():+.3f} scatter {s:.3f} max {nul.max():+.3f} -> 0.5 is {(V[-1]-nul.mean())/s:+.1f} scatter; {(nul>=V[-1]).sum()} phases as deep")
        if ri==0 and hw==.55: print('     by phase: '+' '.join(f"{p:.2f}:{v:+.2f}" for p,v in zip(phs,V)))
    S=load(tic,ri=0,extra_mask=lambda t:np.abs(phase(t,P,T0+.5*P))<.62*D/24); e,_=events(tic,S,P,T0,D,SH[tic],phoff=.5); e=e[(e.fI>=.75)&(e.fL>=.5)&(e.fR>=.5)&np.isfinite(e.A)]; print('     phase 0.5 by sector: '+' '.join(f"S{k}:{wm(u.A,u.e)[0]:+.2f}({wm(u.A,u.e)[1]:.2f})" for k,u in e.groupby('sec')),flush=True)
