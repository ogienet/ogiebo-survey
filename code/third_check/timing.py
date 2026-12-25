import sys; sys.path.insert(0,'/home/claude/skeptic3/code'); from lc import *
for tic in EP:
    P,T0,D=EP[tic]; Dd=D/24; S=load(tic,ri=0 if tic in (88776521,149395591,171426934) else 1); k,b,ar=SH[tic]; o=[]
    for s in S:
        n=np.round((s['t']-T0)/P); x=s['t']-T0-n*P; q=np.abs(x)<max(2*Dd,.17); x,y=x[q],s['y'][q]; sh=np.arange(-.03,.0301,.001); c=[]
        for h in sh:
            m=model(x-h,P,k,b,ar,s['cad']*.99); X=np.c_[np.ones(len(x)),-m]; cc,*_=np.linalg.lstsq(X,y,rcond=None); c.append(((y-X@cc)**2).sum()/s['sig']**2)
        c=np.array(c); i=int(np.clip(c.argmin(),4,len(c)-5)); p=np.polyfit(sh[i-4:i+5],c[i-4:i+5],2); o.append((s['sec'],np.median(n),-p[1]/2/p[0]*1440,1440/np.sqrt(p[0])))
    o=np.array(o); w=1/np.hypot(o[:,3],.3)**2; n0=np.average(o[:,1],weights=w); cf,cv=np.polyfit(o[:,1]-n0,o[:,2],1,w=np.sqrt(w),cov='unscaled') if len(o)>2 else (np.array([0,0]),np.eye(2)); r=o[:,2]-np.polyval(cf,o[:,1]-n0); chi=(w*r**2).sum(); print(f"TIC {tic}: observed minus given ephemeris (min):",' '.join(f"S{int(a)}:{c_:+.1f}({d:.1f})" for a,_,c_,d in o),f"| dP {cf[0]*60:+.2f}+-{np.sqrt(cv[0,0])*60:.2f} s ({cf[0]/np.sqrt(cv[0,0]):+.1f} sig), offset {cf[1]:+.1f}+-{np.sqrt(cv[1,1]):.1f} min, chi2 after {chi:.1f}/{len(o)-2} before {(w*o[:,2]**2).sum():.1f}/{len(o)} | drift to Jan 2027 (BTJD 4400): {cf[0]*((4400-T0)/P-n0)+cf[1]:+.0f} min",flush=True)
