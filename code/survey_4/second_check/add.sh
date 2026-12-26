# add.sh tic...   (tics must be in targets_all.csv)
cd /home/claude/skeptic8
python3 code/sectors.py > /dev/null
python3 - "$@" <<'E'
import sys; sys.path.insert(0,'code')
from gaia_nb import tap,B,T; import pandas as pd,re
src=open('code/gaia_q.py').read(); cols=re.search(r'cols="([^"]+)"',src)[1]; D=pd.read_csv('gaia/neighbours.csv')
for t in T:
    if t['tic'] not in sys.argv[1:]: continue
    r=tap(f"select {cols}, distance(point({t['ra']},{t['dec']}),point(ra,dec))*3600 as sep from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({t['ra']},{t['dec']},{180/3600.}))"); r['tic']=int(t['tic']); D=pd.concat([D[D.tic!=int(t['tic'])],r]); print(t['tic'],len(r))
D.to_csv('gaia/neighbours.csv',index=False)
ids=','.join(t['gaia_dr4'] for t in T)
for tb in ('ap_xp','all_source_rvs'):
    r=tap(f"select * from gaiadr4.{tb} where source_id in ({ids})"); r.to_csv(f"{B}gaia/tab_{tb}.csv",index=False); print(tb,r.shape)
E
python3 code/gaia_ep.py EPOCH_PHOTOMETRY | cut -c1-60
python3 code/ztf_get.py "$@" | cut -c1-120
python3 - "$@" <<'E'
import json,subprocess,sys
S=json.load(open('out/sectors.json')); a=[f"{t}:{','.join(str(int(x['sector'])) for x in S[t] if int(x['sector'])<1000)}" for t in sys.argv[1:]]; subprocess.run(['python3','code/dl.py','4']+a)
E
python3 code/prf_dl.py | tail -1
python3 code/tess.py "$@" | cut -c1-200; python3 code/refine.py "$@" | cut -c1-280; python3 code/tess.py "$@" > /dev/null; python3 code/phys.py "$@" | cut -c1-420; python3 code/ztfgaia.py "$@" | cut -c1-260; python3 code/lum.py | grep -E "$(echo $@ | tr ' ' '|')" | cut -c1-300
python3 code/summ.py "$@" | cut -c1-420
