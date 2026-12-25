import sys; from rvk2 import *; import pandas as pd
tic,sid,P,T0=165157353,890644520610567808,1.02666,None
G=pd.read_csv('work/gauntlet.csv').drop_duplicates('tic',keep='last').set_index('tic').loc[tic]; P,T0=G.P,G.t0; print('P,T0',P,T0)
r=gaia_product(sid,'EPOCH_PARAMETERS_RVS_SINGLE'); print(r[['radial_velocity','radial_velocity_error','expected_sig_to_noise','rv_invalid_reason','grvs_mag']].describe().loc[['count','mean','min','max']].round(2).to_string())
tm=[6512940226435062656,1107146846976017152,5060105897197110144]
V,L,p=run(tic,f'work/rvs_{tic}.zip',sid,P,T0,tm); s=L.sum(0); o=np.argsort(s)[::-1]; print('stack top peaks:',[(V[i],round(s[i]-np.median(s),1)) for i in o[:6]]); 
# local maxima
lm=[i for i in range(1,len(V)-1) if s[i]>s[i-1] and s[i]>s[i+1]]; lm=sorted(lm,key=lambda i:-s[i])[:6]; print('separate peaks:',[(V[i],round(s[i]-np.median(s),1)) for i in lm])
def best(p,Kmax=150): 
    Gm,K,Z=post(V,L,p,Kmax=Kmax,dK=5); a,b=np.unravel_index(Z.argmax(),Z.shape); k0=np.abs(K).argmin(); return Gm[a],K[b],Z.max()-np.median(s),Z.max()-Z[:,k0].max()
g=best(p); print('best orbit gamma %.0f K %.0f strength %.1f, gain over no motion %.1f'%g)
rng=np.random.default_rng(5); sc=[best(rng.uniform(-.5,.5,len(p))) for _ in range(12)]; print('random phases: gain',np.round(sorted(x[3] for x in sc),1),' K',[round(x[1]) for x in sc])
# expected strength if the star were single and steady: inject the template into the real noise
E=load_epochs(f'work/rvs_{tic}.zip'); T=[np.load(f'work/tmpl_{x}.npz') for x in tm]; w0=T[0]['w']; tf=np.nanmean([np.interp(w0,x['w'][np.isfinite(x['f'])],x['f'][np.isfinite(x['f'])]) for x in T],axis=0); st=0
for tid,w,f,e in E:
    k=np.isfinite(f)&np.isfinite(e)&(w>846.8)&(w<869.2); m=np.interp(w[k],w0,tf); mm=np.median(f[k]); st+=0.5*np.sum(((m-m.mean())*mm/e[k])**2)
print('spectra',len(E),'expected strength for a steady star of this brightness ~ %.0f; found %.0f'%(st,s.max()-np.median(s)))
for t2 in (393946979,14826370,257063503):
    E=load_epochs(f'work/rvs_{t2}.zip'); st=0
    for tid,w,f,e in E:
        k=np.isfinite(f)&np.isfinite(e)&(w>846.8)&(w<869.2); m=np.interp(w[k],w0,tf); mm=np.median(f[k]); st+=0.5*np.sum(((m-m.mean())*mm/e[k])**2)
    print('  compare',t2,'expected ~%.0f'%st)
