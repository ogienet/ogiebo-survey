# how well is mid-dip known at the time of each Gaia passage? own mid-time per sector -> own straight-line ephemeris -> expected depth at the passage with its timing error
import sys, os; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from lc import *; import blend as BL; from pairs import pairs, load_g
def sector_time(s,P,T0,D,sh):
    Dd=D/24; k,b,ar=sh; W=max(1.7*Dd,.16)+.03; n=np.round((s['t']-T0)/P); x=s['t']-T0-n*P; X=[];Y=[];N=[]
    for u in np.unique(n):
        j=(n==u)&(np.abs(x)<W); a=x[j]; o=np.abs(a)>.58*Dd
        if (a[o]<0).sum()<2 or (a[o]>0).sum()<2 or (~o).sum()<2: continue
        X.append(a); Y.append(s['y'][j]); N.append(np.full(j.sum(),len(N)))
    if not N: return None
    X=np.concatenate(X); Y=np.concatenate(Y); N=np.concatenate(N); ne=N.max()+1; ex=s['cad']*.99; B=np.zeros((len(X),ne)); B[np.arange(len(X)),N]=1
    g=np.arange(-.045,.0451,.0015); c=np.empty(len(g)); A=np.empty(len(g)); good=np.ones(len(X),bool)
    for it in range(2):
        for i,d in enumerate(g):
            m=model(X-d,P,k,b,ar,ex); M=np.c_[B,-m][good]; C,_,_,_=np.linalg.lstsq(M,Y[good],rcond=None); r=Y[good]-M@C; c[i]=(r**2).sum()/s['sig']**2; A[i]=C[-1]
        c2=np.where(A>0,c,np.inf); i=int(np.argmin(c2))
        if it==0:
            m=model(X-g[i],P,k,b,ar,ex); M=np.c_[B,-m]; C=np.linalg.lstsq(M,Y,rcond=None)[0]; good=np.abs(Y-M@C)<4.5*s['sig']
    f=max(1.,c2.min()/(good.sum()-ne-2)); q=(c2-c2.min())/f; w=np.exp(-.5*q); w/=w.sum(); mu=(w*g).sum(); sd=np.sqrt((w*(g-mu)**2).sum()); return np.median(N*0+(n[np.abs(x)<W]).mean()),mu,max(sd,.0004),ne
if __name__=='__main__':
    rows=[]; EFM=[]
    for tic in ([int(a) for a in sys.argv[1:]] or EP):
        P,T0,D=EP[tic]; sh=SH[tic]; q=[]
        for s in load(tic,ri=BL.RI(tic)):
            r=sector_time(s,P,T0,D,sh)
            if r is not None and r[2]<.02: q.append((s['sec'],)+r)
        q=pd.DataFrame(q,columns=['sec','n','dt','e','ne'])
        X=np.c_[np.ones(len(q)),q.n]; w=1/q.e.values**2; 
        if len(q)<2: print(NAME[tic],tic,'too few sectors'); continue
        CV=np.linalg.inv(X.T@(w[:,None]*X)); C=CV@(X.T@(w*q.dt.values)); chi=(w*(q.dt.values-X@C)**2).sum(); f=max(1.,chi/max(1,len(q)-2)); CV=CV*f; EFM.append((tic,C[0],C[1],CV[0,0],CV[0,1],CV[1,1],len(q),chi)); pd.DataFrame(EFM,columns=['tic','c0','c1','v00','v01','v11','nsec','chi']).to_csv(O+'ephem.csv',index=False)
        g=load_g(tic); r=pairs(tic,'g',g); k,b,ar=sh; d0=100*model(np.array([0.]),P,k,b,ar,1e-5)[0]
        print(f"\n{NAME[tic]} {tic}: {len(q)} sectors, own ephemeris minus adopted: T0 {1440*C[0]:+.1f}+-{1440*np.sqrt(CV[0,0]):.1f} min, P {86400*C[1]:+.3f}+-{86400*np.sqrt(CV[1,1]):.3f} s; scatter chi2 {chi:.1f}/{len(q)-2}; sectors "+' '.join(f"S{int(a.sec)}:{1440*a.dt:+.1f}({1440*a.e:.1f})" for a in q.itertuples()))
        if r is None: print('   no Gaia passage in the dip'); continue
        L=r[5]; num=den=0; numA=denA=0; TL=[]
        for a in L:
            n=np.round((a[0]-T0)/P); o=C[0]+C[1]*n; so=np.sqrt(CV[0,0]+2*n*CV[0,1]+n*n*CV[1,1]); ph=a[1]/24; e=np.array([100*model(np.array([ph-o+z*so]),P,k,b,ar,45/86400.)[0] for z in np.linspace(-2.5,2.5,21)]); wz=np.exp(-.5*np.linspace(-2.5,2.5,21)**2); wz/=wz.sum(); m=(wz*e).sum(); sm=np.sqrt((wz*(e-m)**2).sum()); TL.append((a,o,so,m,sm)); rows.append((tic,a[0],a[1],1440*o,1440*so,a[2],a[3],a[4],m,sm))
            print(f"   Gaia passage {a[1]:+.2f} h (n={int(n)}): own mid-dip there {1440*o:+.1f}+-{1440*so:.1f} min; measured {a[2]:.2f}+-{a[3]:.2f}%, expected for the planet {a[4]:.2f} (adopted) / {m:.2f}+-{sm:.2f} (own timing): {(a[2]-m)/np.hypot(a[3],sm):+.1f} sig")
        sc=np.linspace(0,1.6,161); c=np.array([sum(((a[2]-x*m)/np.hypot(a[3],x*sm))**2+2*np.log(np.hypot(a[3],x*sm)) for a,o,so,m,sm in TL) for x in sc]); w=np.exp(-.5*(c-c.min())); w/=w.sum(); mu=(w*sc).sum(); sd=np.sqrt((w*(sc-mu)**2).sum()); print(f"   Gaia G depth with timing errors: {mu*d0:.2f}+-{sd*d0:.2f}% (before: {r[0]:.2f}+-{r[1]:.2f}); planet expects {d0:.2f}",flush=True); 
    pd.DataFrame(rows,columns=['tic','t','ph_h','own_off_min','own_err_min','dy','edy','exp_adopted','exp_own','sexp_own']).to_csv(O+'timing.csv',index=False)
