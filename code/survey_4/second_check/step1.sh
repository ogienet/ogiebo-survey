#!/bin/bash
# neighbours, stellar parameters, brightness data and ground photometry of the 17 stars (first half of add.sh)
cd /home/claude/skeptic8; export PYTHONPATH=/home/claude/skeptic8/code; IDS=$(python3 -c "import pandas as pd;print(*pd.read_csv('targets_all.csv').tic)")
python3 code/sectors.py | cut -c1-200
python3 - $IDS <<'P'
import sys; sys.path.insert(0,'code')
from gaia_nb import tap,B,T; import pandas as pd,re,concurrent.futures as cf
src=open('code/gaia_q.py').read(); cols=re.search(r'cols="([^"]+)"',src)[1]
def one(t):
    r=tap(f"select {cols}, distance(point({t['ra']},{t['dec']}),point(ra,dec))*3600 as sep from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({t['ra']},{t['dec']},{180/3600.}))"); return t,r
D=[]
with cf.ThreadPoolExecutor(3) as ex:
    for t,r in ex.map(one,T):
        if isinstance(r,str): print(t['tic'],'ERR',r[:200],flush=True); continue
        r['tic']=int(t['tic']); D.append(r); print(t['tic'],len(r),flush=True)
pd.concat(D).to_csv(B+'gaia/neighbours.csv',index=False)
ids=','.join(t['gaia_dr4'] for t in T)
for tb in ('ap_xp','all_source_rvs'):
    r=tap(f"select * from gaiadr4.{tb} where source_id in ({ids})"); r.to_csv(f"{B}gaia/tab_{tb}.csv",index=False); print(tb,r.shape,flush=True)
P
python3 code/gaia_ep.py EPOCH_PHOTOMETRY | cut -c1-90
python3 code/ztf_get.py $IDS | cut -c1-120
echo STEP1_DONE
