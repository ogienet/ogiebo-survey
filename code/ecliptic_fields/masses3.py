# companion mass limits from tides (undiluted), with an injection test of the method
import numpy as np, pandas as pd, sys, io; import phasecurve, ffi
R=pd.read_csv('work/final3.csv').set_index('tic'); R['dil']=pd.read_csv('work/masses3.csv').set_index('tic').D; F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); import glob,re
def secs(t): return sorted(int(re.search(r'_s(\d+)',x).group(1)) for x in glob.glob(f'tpf/{t}_s*.fits'))
def usable(t,f,r): 
    S=[]
    for s in secs(t):
        try:
            b=ffi.phot(f'tpf/{t}_s{s:04d}.fits',f.ra,f.dec,r.P,r.T0,r.T14h/24)
            if b is not None and len(b['t'])>200 and b['s']<0.12: S.append(s)
        except Exception: pass
    return S
orig=ffi.phot; out=[]
for t in map(int,sys.argv[1:]):
    f=F.loc[t]; r=R.loc[t]; S=usable(t,f,r); g=float(np.clip(0.45*(5200/f.teff)**1.5,0.25,0.7)); u=0.55; al=0.15*(15+u)*(1+g)/(3-u); amp=al*r.aR**-3*(1-(r.b/r.aR)**2)
    pc=phasecurve.run(t,f.ra,f.dec,r.P,r.T0,r.T14h/24,S,verbose=False); D=min(1.0,max(r.dil,0.02)); M=-pc['cos2'][0]/amp/D*f.mfl*1047.6; eM=pc['cos2'][1]/amp/D*f.mfl*1047.6
    # inject the tide a 0.1 Msun star would raise and recover it
    A=amp*D*0.1/f.mfl
    def fake(fn,ra,dec,P,t0,dur,**k):
        b=orig(fn,ra,dec,P,t0,dur,**k); 
        if b is not None: b['raw']=b['raw']*(1-A*np.cos(4*np.pi*(b['t']-r.T0)/r.P))
        return b
    phasecurve.phot=fake; pi=phasecurve.run(t,f.ra,f.dec,r.P,r.T0,r.T14h/24,S,verbose=False); phasecurve.phot=orig; Mi=-pi['cos2'][0]/amp/D*f.mfl*1047.6
    out.append(dict(tic=t,m_tide=M,em_tide=eM,inj=Mi-M,cos1=pc['cos1'][0]*1e6/D,ecos1=pc['cos1'][1]*1e6/D,sec=pc['sec'][0]*1e6/D,esec=pc['sec'][1]*1e6/D)); print(f"{t} tide mass {M:.0f} +- {eM:.0f} MJ (injected 105 MJ -> +{Mi-M:.0f}) | cos1 {out[-1]['cos1']:.0f}+-{out[-1]['ecos1']:.0f} sec {out[-1]['sec']:.0f}+-{out[-1]['esec']:.0f} ppm (k^2={1e6*r.k**2:.0f})",flush=True)
import os; pd.DataFrame(out).to_csv(f"work/masses{os.environ.get('SFX','')}.csv",index=False)
