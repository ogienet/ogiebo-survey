import sys; sys.path.insert(0,'/home/claude/skeptic2/code')
from gaia_nb import tap
import pandas as pd, numpy as np
O='/home/claude/skeptic3/data/'
def show(n,q):
    r=tap(q); print('\n##',n)
    if isinstance(r,str): print('ERR',r[:300]); return
    r.to_csv(O+n+'.csv',index=False); print(r.shape); 
    if len(r): x=r.T; x=x[x.notna().any(axis=1)]; print(x.to_string()[:7000])
ids='64672487968175616,632918617100823680,91653506880644096,681693743184163456,2596966754509542784,687481568096635008,2784574014079749632'
ex='687481568096635009,687481572391219200,2784572540906433024,64672483672998912'
show('env',f"select * from gaiadr4.gaia_source_environment where source_id in ({ids},{ex})")
show('comp',f"select * from gaiadr4.gaia_source where source_id in (2784572540906433024,64672483672998912)")
show('optpair',f"select * from gaiadr4.optical_pair where source_id in ({ids},{ex})")
show('nssmult',f"select * from gaiadr4.nss_multiplicity where source_id in ({ids},{ex})")
show('flags',f"select * from gaiadr4.all_source_flags where source_id in ({ids},{ex})")
