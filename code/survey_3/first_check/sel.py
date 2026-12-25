# everything Gaia has not already shown to be on another star
import pandas as pd, numpy as np
b=pd.read_csv('work/stageB.csv').drop_duplicates('gaia'); err=b.g_sc/np.sqrt(b.g_nin.clip(lower=1)); r=b.g_dep/b.depth
off=(b.g_nin>=2)&(b.g_dep+3*err<0.45*b.depth); deep=(b.g_dep>0.06)&(b.g_sig>8); var=(b.g_sc>1.5*b.depth)&(b.g_sc>0.02)
b['gclass']=np.where(off,'off-star',np.where(deep,'stellar eclipse',np.where(var,'variable',np.where((b.g_sig>=4)&r.between(.5,1.9),'on-star','undecided')))); b[['tic','P','depth','g_nin','g_dep','g_sig','gclass']].to_csv('work/gclass.csv',index=False)
import os; done=set(pd.read_csv('work/gauntlet.csv').tic) if os.path.exists('work/gauntlet.csv') else set()
print(*[int(t) for t,c in zip(b.tic,b.gclass) if c in('on-star','undecided') and t not in done])
