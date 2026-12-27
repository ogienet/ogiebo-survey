# DR3 RUWE of the near-bar signals whose DR4 RUWE is empty
import sys; sys.path.insert(0,'/home/claude/night/chk/hub3/kit')
from cosmic import net
import pandas as pd, warnings; warnings.filterwarnings('ignore')
L=pd.read_csv('/home/claude/laptop6.csv'); near=[int(l.split()[0]) for l in open('/home/claude/lam/near.txt')]; q=L[L.tic.isin(near)&L.ruwe.isna()]; print(len(q))
f=pd.read_csv('/home/claude/np5/work/finalists.csv'); q=pd.concat([q[['tic','ra','dec','T','P']],f[f.tic.isin(near)&f.ruwe.isna()][['tic','ra','dec','T','P']]])
for r in q.itertuples():
    x=net.vizier('I/355/gaiadr3',float(r.ra),float(r.dec),5,cols=['Source','Plx','e_Plx','Gmag','RUWE','IPDfmp','Solved'],tries=2,timeout=60); d=list(x.values())[0]; print(r.tic,round(r.T,2),d.to_string(header=False).replace('\n',' || '))
