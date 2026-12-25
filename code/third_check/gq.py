import sys; sys.path.insert(0,'/home/claude/skeptic2/code')
from gaia_nb import tap
import pandas as pd, numpy as np
O='/home/claude/skeptic3/data/'
ids={113955503:64672487968175616,155011790:632918617100823680,88776521:91653506880644096,171426934:681693743184163456,145752521:2596966754509542784,149395591:687481568096635008,384880905:2784574014079749632}
r=tap("select * from gaiadr4.gaia_source where source_id in (%s)"%','.join(map(str,ids.values())))
if isinstance(r,str): print(r[:500]); sys.exit()
inv={v:k for k,v in ids.items()}; r['tic']=r.source_id.map(inv); r.to_csv(O+'gaia_full.csv',index=False)
print(r.shape); x=r.set_index('tic').T; x=x[x.notna().any(axis=1)]; print(x.to_string())
