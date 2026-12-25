# absolute dip (e/s) against aperture radius compared with the point-spread function of a source at the target / at each neighbour (independent of the static background level)
import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from diffim import *
RAD=np.array([0.75,1.0,1.5,2.0,2.5,3.0,3.5])
sel=[int(a) for a in sys.argv[1:]] or list(EP); tab=[]
for tic in sel:
    d,A=go(tic); per=[]
    for sec,Ae,V,DE,prf,px,py,ti,ft,nb,w in A:
        ny=nx=13; yy,xx=np.mgrid[:ny,:nx]; ms=np.array([X.apmask(ny,nx,px[ti],py[ti],R).ravel() for R in RAD]); ee=np.array([(prf(yy-py[ti],xx-px[ti]).ravel()*m).sum() for m in ms])
        # local ring background of the difference image: none / constant removed from r>4.5
        r=np.hypot(xx-px[ti],yy-py[ti]).ravel(); ring=(r>4.3)&(r<6.5); q=[]
        for a in Ae: c=np.median(a[ring]); q.append([((a-c)*m).sum()/(ft*e)*100 for m,e in zip(ms,ee)])
        per.append(np.array(q))
    Q=np.vstack(per); W=np.concatenate([1/a[2] for a in A]); m=np.average(Q,axis=0,weights=W); s=np.array([np.std(Q[:,j]-m[j],ddof=1) for j in range(len(RAD))])/np.sqrt(len(Q)); dd=Q-Q[:,[1]]; md=dd.mean(0); sd=dd.std(0,ddof=1)/np.sqrt(len(Q))
    print(f"TIC {tic} absolute dip / (catalogue flux x PSF fraction), %:",' '.join(f"r{R}:{a:.3f}({b:.3f})" for R,a,b in zip(RAD,m,s))); print("      minus r1.0:",' '.join(f"{a:+.3f}({b:.3f})" for a,b in zip(md,sd)))
    print("      per sector r1.0/r3.0:",' '.join(f"S{a[0]}:{p[:,1].mean():.2f}/{p[:,5].mean():.2f}({p[:,5].std(ddof=1)/np.sqrt(len(p)):.2f})" for a,p in zip(A,per)),flush=True)
