# public velocities (from the checker's work-up kit) against the transit phase: swing K with free level, for zero-point shifts of LAMOST low resolution
import numpy as np,pandas as pd
T=pd.read_csv('/home/claude/v5/table.csv').set_index('tic'); V=pd.read_csv('/home/claude/night/chk/out23/velocities.csv'); V['tic']=[int(s.split('-')[1]) for s in V.star]
for t in (437763624,440633924,155999126,357497707):
    r=T.loc[t]; P,Tc=r.P,r.Tc-2457000; q=V[(V.tic==t)&V.bjd.notna()].copy(); q['ph']=((q.bjd-Tc)/P)%1; q['ephase']=np.abs((q.bjd-Tc)/P)*r.eP/P
    print(t,'P',round(P,6),'+-',round(r.eP*86400,2),'s  K for 1 MJ %.0f m/s, for 80 MJ %.1f km/s, 105 MJ %.1f'%(r.K1,r.K1*80/1000,r.K1*105/1000)); print(q[['inst','bjd','rv','err','snr','ph','ephase']].round(3).to_string())
