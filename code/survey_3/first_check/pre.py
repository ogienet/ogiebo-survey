# cheap rules first (Gaia flags, companion size), so the expensive ground-data step runs only on stars that can still pass
import pandas as pd, numpy as np, os, sys; sys.argv=['x']; sys.path.insert(0,'/home/claude/belt')
from hr import excess
F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); S=[int(x) for x in open('work/sel.txt').read().split()]; keep=[]; n={}
for t in S:
    if t not in F.index: n['no Gaia row']=n.get('no Gaia row',0)+1; continue
    f=F.loc[t]; R=f.rfl if np.isfinite(f.rfl) else np.nan; rp=np.sqrt(f.depth/1.15)*R*9.731; hx=excess(f.bprp4,f.gm,f.plx) if np.isfinite(f.plx) and f.plx>0 else np.nan
    why='Gaia binary/poor fit' if (f.ruwe>1.6 or pd.notna(f.nss) or pd.notna(f.efreq) or pd.isna(f.plx)) else ('bigger than 2.3 Jupiters' if rp>2.3 else ('giant or no radius' if (not np.isfinite(R)) or R>2.6 else ''))
    if why: n[why]=n.get(why,0)+1
    else: keep.append(t); print(t,'T%.1f P=%.4f depth %.2f%% R* %.2f Rp~%.2f bprp %.2f HR+%.2f gclass %s nsec %s'%(f['T'],f.P,100*f.depth,R,rp,f.bprp4,hx,f.gclass,f.nsec_ok))
print(n,'keep',len(keep)); open('work/sel2.txt','w').write(' '.join(map(str,keep)))
