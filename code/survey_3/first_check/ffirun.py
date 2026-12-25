from ffi import *; import pandas as pd, sys; from vetlib import ephem, box; import glob,re
a=pd.read_csv('work/stageA_flag.csv').set_index('tic')
for tic in map(int,sys.argv[1:]):
    r=a.loc[tic]; S={}; fs=sorted(glob.glob(f'tpf/{tic}_s*.fits'))
    for f in fs:
        s=int(re.search(r'_s(\d+)',f).group(1))
        try: S[s]=phot(f,r.ra,r.dec,r.P,r.t0,r.dur)
        except Exception as e: print(s,'ERR',repr(e)[:100])
    t=np.concatenate([S[s]['t'] for s in S]); y=np.concatenate([S[s]['y'] for s in S]); w=np.concatenate([np.full(len(S[s]['t']),1/S[s]['s']**2) for s in S]); sec=np.concatenate([np.full(len(S[s]['t']),s) for s in S])
    e=ephem(t,y,w,r.P,r.dur,dP=0.0004,over=8); print(tic,'joint',{k:round(float(v),6) for k,v in e.items()}); 
    for s in S: k=sec==s; d=box(t[k],y[k],w[k],e['P'],e['t0'],e['dur']); print('  S',s,'ap',S[s]['rad'],S[s]['npix'],'px cad',round(S[s]['cad']*1440,1),'sig %.2f%%'%(100*S[s]['s']),'depth %.2f +- %.2f %%'%(100*d[0],100*d[1]))
    for lab,P,t0 in (('odd',2*e['P'],e['t0']),('even',2*e['P'],e['t0']+e['P']),('sec .5',e['P'],e['t0']+e['P']/2)): d=box(t,y,w,P,t0,e['dur']); print('  ',lab,'%.3f +- %.3f %%'%(100*d[0],100*d[1]))
    np.savez(f'work/ffi_{tic}.npz',t=t,y=y,w=w,sec=sec)
