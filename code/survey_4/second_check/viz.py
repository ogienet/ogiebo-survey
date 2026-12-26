import pandas as pd, numpy as np, warnings, concurrent.futures as cf, sys; warnings.filterwarnings('ignore')
from astroquery.vizier import Vizier
from astropy.coordinates import SkyCoord
import astropy.units as u
B='/home/claude/skeptic8/'; T=pd.read_csv(B+'targets_ref.csv')
KW=('var','eclips','binar','transit','planet','rotat','tess','ztf','asas','atlas','exopl','toi','candidate','period')
def one(t):
    try:
        v=Vizier(columns=['*'],row_limit=3,timeout=100,vizier_server='vizier.cfa.harvard.edu'); r=v.query_region(SkyCoord(t.ra*u.deg,t.dec*u.deg),radius=3*u.arcsec)
        o=[]
        for k in r.keys():
            d=(r[k].meta.get('description') or '').lower()
            if any(w in d for w in KW): o.append((k,(r[k].meta.get('description') or '')[:90]))
        return t.tic,len(r),o
    except Exception as e: return t.tic,-1,repr(e)[:200]
with cf.ThreadPoolExecutor(3) as ex:
    for a in ex.map(one,T.itertuples()): print(a[0],a[1],a[2] if isinstance(a[2],str) else ''); [print('    ',x) for x in (a[2] if not isinstance(a[2],str) else [])]
