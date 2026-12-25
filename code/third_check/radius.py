# planet radius with the TESS light share FIXED from Gaia neighbours (+-3%) instead of free; own fold, density prior 12%
import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from blend import *
OLD={113955503:.803,155011790:1.184,88776521:1.026,171426934:1.098,145752521:1.068,149395591:1.120,384880905:.912}
for tic in EP:
    P,T0,D=EP[tic]; F=folded(tic); M,R=NOM[tic]; ar=(74.6*M*P**2)**(1/3)/R; k0=np.sqrt(pd.read_csv(O+'aper.csv').query('tic==@tic and r==1.0').cor.iloc[0]/100)*.95; ks=[]
    for dl in (.97,1.0,1.03): o=fit(F,P,lambda k:ar,dl,'pl',[(k0,b,0,0) for b in (.05,.5,.8)]); ks.append((o.x[0],o.x[1],2*o.cost))
    o=fit(F,P,lambda k:ar,1.0,'pl',[(k0,b,0,0) for b in (.05,.5,.8)]); C=np.linalg.pinv(o.jac.T@o.jac); ek=np.sqrt(C[0,0]+((ks[0][0]-ks[2][0])/2)**2); eR=R*.05; Rp=o.x[0]*R*9.731; e=Rp*np.hypot(ek/o.x[0],.05); print(f"TIC {tic}: k={o.x[0]:.4f}+-{ek:.4f} b={o.x[1]:.2f} -> Rp={Rp:.2f}+-{e:.2f} RJ (final.csv {OLD[tic]:.2f}, {100*(OLD[tic]/Rp-1):+.0f}%)",flush=True)
