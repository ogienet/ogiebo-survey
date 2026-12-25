
"""Search every new candidate again from scratch, without telling the program the period."""
import os, sys, pickle, subprocess, time, numpy as np, pandas as pd
sys.path.insert(0,os.getcwd()); import phot; phot.C=os.environ['CS_WORKDIR']+'/.cache/fpp2/'; C2=phot.C
import odds, fakes, gpu_transit_search as gts
T=pd.read_csv('north_candidates.csv'); T=T[T.group.isin(['strong','likely','unclear'])]; LC=pickle.load(open(C2+'lc.pkl','rb')); B=[]
for l in LC:                       # put sectors with too strong a sky subtraction on the common scale
    if 'err' in l or not .05<l['cf']<4: continue
    f=.9/l['cf']; l['y']=1+(l['y']-1)*f; l['cf']=.9
def temp(): return int(subprocess.run(['/usr/lib/wsl/lib/nvidia-smi','--query-gpu=temperature.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=20).stdout)
for r in T.itertuples():
    while temp()>84: time.sleep(4)
    try:
        t,y,s=fakes.flat(LC,int(r.tic)); fl=gts.find_planets(t,y,s,passes=2,min_strength=6.5,pmin=.4,pmax=20.,oversample=2,widths=(3,6,12,24,48,96),burst=4e8)
        for i,p in enumerate(fl): B.append(dict(group=r.group,tic=int(r.tic),rank=i+1,period=p['period'],t0=p['t0'],duration_h=p['duration_h'],strength=p['strength'],depth_ppm=p['depth_ppm'],odd_ppm=p['odd_ppm'],even_ppm=p['even_ppm'],transits=p['transits'],listed=r.year_days,ratio=p['period']/r.year_days,points=t.size,span_d=t.max()-t.min()))
        print(f"{r.group} {int(r.tic)} listed {r.year_days:.6f}: "+' | '.join(f"{p['period']:.6f} d ({p['period']/r.year_days:.5f}x) strength {p['strength']:.1f} depth {p['depth_ppm']/1e4:.2f}%" for p in fl),flush=True)
    except Exception as e: print(int(r.tic),'FAILED',repr(e)[:200],flush=True)
    pd.DataFrame(B).to_csv('.cache/fpp2/blind.csv',index=False)
print('BLIND DONE',time.strftime('%H:%M:%S'),flush=True)
