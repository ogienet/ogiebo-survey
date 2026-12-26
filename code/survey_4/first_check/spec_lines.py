# lines for the laptop's odds: tic K lo hi M eM (Jupiter masses from Gaia's spectra; M = K / (K of the smallest star) x 83.8), and the best equal-pair fit where tested
import pandas as pd, numpy as np, os, sys
R=pd.read_csv('work/rvs_results.csv').drop_duplicates('tic',keep='last'); T=pd.read_csv('work/twin2.csv').drop_duplicates('tic',keep='last').set_index('tic') if os.path.exists('work/twin2.csv') else pd.DataFrame()
W=[int(x) for x in sys.argv[1:]]
for r in R.itertuples():
    if W and r.tic not in W: continue
    k=r.Kstar/83.8; tw=float(T.loc[r.tic].twin_best) if len(T) and r.tic in T.index else 0.
    print(r.tic,round(r.K,2),round(r.K16,2),round(r.K84,2),round(r.K/k,1),round((r.K84-r.K16)/2/k,1),round(r.stack,0),round(tw,1))
