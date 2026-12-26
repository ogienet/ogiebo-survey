import sys; sys.path.insert(0,'/home/claude/skeptic8/code')
from gaia_nb import tap,T,B
import pandas as pd, concurrent.futures as cf, re
new=['406537067','165223755']; TT=[t for t in T if t['tic'] in new]
src=open(B+'code/gaia_q.py').read(); cols=re.search(r'cols="([^"]+)"',src)[1]
def nbq(t):
    r=tap(f"select {cols}, distance(point({t['ra']},{t['dec']}),point(ra,dec))*3600 as sep from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({t['ra']},{t['dec']},{100/3600.}))")
    if isinstance(r,str): print(t['tic'],r); return None
    r['tic']=t['tic']; return r
def tq(tb):
    ids=','.join(t['gaia_dr4'] for t in T)
    r=tap(f"select * from gaiadr4.{tb} where source_id in ({ids})"); return tb,r
with cf.ThreadPoolExecutor(3) as ex:
    A=[r for r in ex.map(nbq,TT) if r is not None]
    D=pd.read_csv(B+'gaia/neighbours.csv'); D=pd.concat([D[~D.tic.astype(str).isin(new)]]+A); D.to_csv(B+'gaia/neighbours.csv',index=False); print([len(a) for a in A],flush=True)
    for tb,r in ex.map(tq,['nss_two_body_orbit','nss_multiplicity','nss_resolved_pair','vari_eclipsing_binary','vari_planetary_transit','vari_compact_companion','ap_xp','all_source_rvs','vari_classifier_result']):
        if isinstance(r,str): print(tb,'ERR',r[:100],flush=True)
        else: r.to_csv(f"{B}gaia/tab_{tb}.csv",index=False); print(tb,r.shape,flush=True)
