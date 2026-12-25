import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from lc import *
RAD=(1.0,1.5,2.0,2.5,3.0); rows=[]
import os
SEL=[int(a) for a in sys.argv[1:]] or list(EP)
for tic in SEL:
    P,T0,D=EP[tic]; res={}
    for ri in range(5):
        S=load(tic,ri=ri); E,d0=events(tic,S,P,T0,D,SH[tic]); E=E[(E.fI>=.75)&(E.fL>=.5)&(E.fR>=.5)&np.isfinite(E.A)]; res[ri]=E.set_index(['sec','n'])
        cf={s['sec']:s['cf'] for s in S}; res[ri]['cf']=[cf[i[0]] for i in res[ri].index]
    line=f"\nTIC {tic}"; A=[]
    for ri in range(5):
        e=res[ri]; m=wm(e.A,e.e); raw=wm(e.A*e.cf,e.e*e.cf); A.append((m[0],m[1])); 
        # paired ratio to r=1.5 aperture
        j=e.join(res[1][['A','e']],rsuffix='_r').dropna(); d=(j.A-j.A_r); md=d.mean(); ed=d.std()/np.sqrt(len(d)); 
        line+=f"\n  r={RAD[ri]}px: raw {raw[0]:.3f}%  corrected {m[0]:.3f}+-{m[1]:.3f}%  cf {np.median(e.cf):.2f}  minus r1.5: {md:+.3f}+-{ed:.3f}"
        rows.append(dict(tic=tic,r=RAD[ri],raw=raw[0],cor=m[0],ecor=m[1],cf=np.median(e.cf),diff=md,ediff=ed,n=len(e)))
    # slope of corrected depth vs r by paired differences r=3 minus r=1
    j=res[4].join(res[0][['A','e']],rsuffix='_r').dropna(); d=j.A-j.A_r; line+=f"\n  r3-r1: {d.mean():+.3f}+-{d.std()/np.sqrt(len(d)):.3f}"
    j=res[2].join(res[0][['A','e']],rsuffix='_r').dropna(); d=j.A-j.A_r; line+=f"  r2-r1: {d.mean():+.3f}+-{d.std()/np.sqrt(len(d)):.3f}"
    print(line,flush=True)
_n=pd.DataFrame(rows)
if len(SEL)<len(EP) and os.path.exists(O+'aper.csv'): _o=pd.read_csv(O+'aper.csv'); _n=pd.concat([_o[~_o.tic.isin(SEL)],_n])
_n.to_csv(O+'aper.csv',index=False)
