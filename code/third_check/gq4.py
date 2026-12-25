import sys, urllib.request; sys.path.insert(0,'/home/claude/skeptic2/code')
from gaia_nb import tap
import pandas as pd, numpy as np, os
O='/home/claude/skeptic3/data/'
def show(n,q):
    r=tap(q); print('\n##',n)
    if isinstance(r,str): print('ERR',r[:300]); return
    r.to_csv(O+n+'.csv',index=False); print(r.shape)
    if len(r): x=r.T; x=x[x.notna().any(axis=1)]; print(x.to_string()[:5000])
show('env_parent',"select * from gaiadr4.gaia_source_environment where parent_source_id=687481568096635008")
show('env_pos',"select source_id,parent_source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,distance_to_parent_source,parent_env_flag,matched,matched_to_parent from gaiadr4.gaia_source_environment where 1=contains(point(ra,dec),circle(139.328782,24.316009,0.0015))")
def dl(sid,typ):
    f=f'{O}{sid}_{typ}.dat'
    if not os.path.exists(f):
        u=f"https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE={typ}&ID=Gaia+DR4+{sid}&RELEASE=Gaia+DR4&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD"
        b=urllib.request.urlopen(u,timeout=200).read(); open(f,'wb').write(b)
    print(sid,typ,os.path.getsize(f),open(f,'rb').read(80))
for s,ty in ((2784572540906433024,'EPOCH_PHOTOMETRY'),(64672483672998912,'EPOCH_PHOTOMETRY'),(687481572391219200,'EPOCH_PHOTOMETRY')):
    try: dl(s,ty)
    except Exception as e: print(s,ty,'ERR',str(e)[:200])
