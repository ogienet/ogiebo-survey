# ZTF curves already fetched for the second check -> the format of stageC2.getz (objects within 1.5 arcsec)
import pandas as pd, numpy as np, pickle, os
os.makedirs('work/ztf',exist_ok=True); a=pd.read_csv('work/stageA_flag.csv')
for t in a.tic:
    f=f'/home/claude/skeptic8/ztf/{t}.pkl'; out=f'work/ztf/{t}.pkl'
    if not os.path.exists(f): print(t,'no ZTF file'); pickle.dump(None,open(out,'wb')); continue
    d=pd.read_pickle(f); d=d[d.sep<1.5]; rows=[]
    for _,q in d.iterrows():
        L=q.lightcurve
        if not isinstance(L,dict): L={k:[x[k] for x in L] for k in ('hmjd','mag','magerr','catflags')}
        n=len(L['hmjd']); rows.append(pd.DataFrame(dict(t=np.array(L['hmjd'],float)-56999.5+69.2/86400,mag=np.array(L['mag'],float),err=np.array(L['magerr'],float),flag=np.array(L.get('catflags',np.zeros(n)),float),fid=q.filterid,oid=q.objectid)))
    z=pd.concat(rows,ignore_index=True) if rows else None; pickle.dump(z,open(out,'wb')); print(t,0 if z is None else z.groupby('fid').size().to_dict())
