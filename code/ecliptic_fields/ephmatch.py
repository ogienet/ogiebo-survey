# does any other star share a candidate's period and clock? (light spilling from an eclipsing star elsewhere on the camera shows up on many stars at once)
import sys, glob, numpy as np, pandas as pd
C=pd.concat([pd.read_csv('/home/claude/belt/work/final.csv')]).set_index('tic'); F=pd.read_csv('/home/claude/belt/work/finalists.csv').drop_duplicates('tic').set_index('tic'); ids=[int(x) for x in sys.argv[1:]] or list(C.index)
for fn in sorted(glob.glob('/home/claude/belt/work/s00*-cam?.csv')):
    try: d=pd.read_csv(fn,on_bad_lines='skip')
    except Exception as e: print(fn,e); continue
    d=d[np.isfinite(d.P)&np.isfinite(d.t0)]
    for t in ids:
        if t not in d.tic.values: continue
        P,T0=C.loc[t].P,C.loc[t]['T0']; me=d[d.tic==t].iloc[0]; cd=np.cos(np.radians(me.dec)); s=np.hypot((d.ra-me.ra)*cd,d.dec-me.dec)*3600; hit=np.zeros(len(d),bool); note=np.full(len(d),'',object)
        for m,l in ((1,'P'),(2,'2P'),(0.5,'P/2')):
            k=np.abs(d.P/(P*m)-1)<0.004; E=np.round((d.t0-T0)/(P*min(m,1))); dt=np.abs(d.t0-T0-E*P*min(m,1)); q=k&(dt<0.05); hit|=q; note[q.values]=l
        h=d[hit&(d.tic!=t)].assign(sep=s[hit&(d.tic!=t)],n=note[(hit&(d.tic!=t)).values]).sort_values('sep'); print(fn[-15:-4],t,'P %.4f T %.2f depth %.4f'%(P,me['T'],me.depth),'| same clock:',len(h),'nearest:',[(int(x.tic),round(x.sep),round(x['T'],1),round(x.depth,4),round(x.snr,0),x.n) for _,x in h.head(4).iterrows()])
