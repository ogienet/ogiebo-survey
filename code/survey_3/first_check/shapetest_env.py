# shape test that allows for neighbour light: best planet-crossing-this-star model against a free shape
import numpy as np, pickle, pandas as pd, sys; from scipy.optimize import minimize; from gauntlet import flux
import os; R=pd.read_csv(os.environ.get('INCSV','work/final.csv')).set_index('tic'); F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); out={}
for t in R.index:
    q=pickle.load(open(f'work/final_{t}.pkl','rb')); B,U,P1=q['B'],q['U'],q['P1']; f=F.loc[t]; rho_g=f.mfl/f.rfl**3*1.411; best=q['best']
    def chi(p,prior):
        dt,b,lr,k,Dl=p
        if not(0<=b<1.6 and .02<k<.7 and .03<Dl<1.8 and -4<lr<4.5) or b>1+k: return 1e12
        a=(np.exp(lr)*(P1*86400)**2*6.674e-8/(3*np.pi))**(1/3)
        if a<=1.2 or b>=a: return 1e12
        c=((lr-np.log(rho_g))/0.30)**2 if prior else 0
        for bn,x,Y,W,ex,ss in B:
            m=flux(x-dt,P1,b,a,k,U[bn],ex,ss)*(Dl if bn=='T' else 1); r=(Y-m)**2*W; c+=np.minimum(r,25 if bn!='T' else 1e9).sum()
        return c
    pl=min((minimize(chi,[best[0],b0,np.log(rho_g),best[3],best[4]],args=(True,),method='Nelder-Mead',options=dict(maxiter=900,xatol=1e-4,fatol=.02,adaptive=True)) for b0 in (best[1],0.3,0.75)),key=lambda z:z.fun)
    fr=min((minimize(chi,x0,args=(False,),method='Nelder-Mead',options=dict(maxiter=900,xatol=1e-4,fatol=.02,adaptive=True)) for x0 in (list(pl.x),[best[0],1.0,np.log(rho_g)-1,min(.45,best[3]*2),best[4]],[best[0],1.15,np.log(rho_g)-.5,.4,best[4]],[best[0],.1,np.log(rho_g)+.8,best[3]*.95,best[4]])),key=lambda z:z.fun)
    out[t]=dict(dshape=pl.fun-fr.fun,k_pl=pl.x[3],b_pl=pl.x[1],k_free=fr.x[3],b_free=fr.x[1],rho_free=np.exp(fr.x[2]),rho_gaia=rho_g); print(t,{k:round(float(v),3) for k,v in out[t].items()},flush=True)
pd.DataFrame(out).T.rename_axis('tic').to_csv(os.environ.get('OUTS','work/shapetest.csv'))
