import numpy as np, pandas as pd, pickle, sys; from final_fit import load, flux; from vetlib import ph
R=pd.read_csv('work/final.csv').set_index('tic'); out=[]
for t in [int(x) for x in sys.argv[1:]]:
    P,t0,dur,U,D=load(t); r=R.loc[t]; q=pickle.load(open(f'work/final_{t}.pkl','rb')); dt,b,lr,k,Dl=q['best']; P0=r.P; T0=r.T0; a=(np.exp(lr)*(P0*86400)**2*6.674e-8/(3*np.pi))**(1/3); win=q['win']
    # reference epoch near the weighted centre of the TESS data to decorrelate P and T0
    tt=np.concatenate([X for bn,X,Y,W,e in D if bn=='T']); E0=int(round((np.median(tt)-T0)/P0)); Tc=T0+E0*P0
    def chi(dP,dT):
        c=0
        for bn,X,Y,W,ex in D:
            x=ph(X,P0+dP,Tc+dT); z=np.abs(x)<win; m=flux(x[z],P0+dP,b,a,k,U[bn],ex,11 if ex>0.015 else (5 if ex>0.005 else (3 if ex>0.002 else 1)))*(Dl if bn=='T' else 1); v=(Y[z]-m)**2*W[z]; c+=np.minimum(v,25 if bn!='T' else 1e9).sum()
        return c
    sp,st=2e-6,1.0e-3; best=(0,0)
    for it in range(3):
        g=np.array([[chi(best[0]+i*sp,best[1]+j*st) for j in(-1,0,1)] for i in(-1,0,1)]); 
        X=[];Y=[]
        for i in(-1,0,1):
            for j in(-1,0,1): X.append([1,i,j,i*i,j*j,i*j]);Y.append(g[i+1,j+1])
        c,_,_,_=np.linalg.lstsq(np.array(X),np.array(Y),rcond=None); H=np.array([[2*c[3],c[5]],[c[5],2*c[4]]]); 
        if np.linalg.det(H)<=0: break
        s=-np.linalg.solve(H,c[1:3]); s=np.clip(s,-1.5,1.5); best=(best[0]+s[0]*sp,best[1]+s[1]*st); C=np.linalg.inv(H/2); eP,eT=np.sqrt(C[0,0])*sp,np.sqrt(C[1,1])*st; sp=max(eP*1.0,1e-8); st=max(eT*1.0,1e-5)
    out.append(dict(tic=t,P=P0+best[0],eP=eP,Tc=Tc+best[1],eTc=eT,epoch=E0)); print(f"{t} P={P0+best[0]:.7f} +- {eP:.7f}  Tc={Tc+best[1]:.5f} +- {eT:.5f}",flush=True)
pd.DataFrame(out).to_csv('work/ephem.csv',index=False)
