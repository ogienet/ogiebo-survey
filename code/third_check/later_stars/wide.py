import sys; sys.path.insert(0,'/home/claude/skeptic2/code'); sys.path.insert(0,'/home/claude/skeptic3/code16'); sys.dont_write_bytecode=True
from gaia_nb import tap
import cfg16 as C, pandas as pd, numpy as np, time
out=[]
for t in C.ORD:
    ra,dec,sid=C.TG[t]; m=C.NB[C.NB.tic==t].sep.max()
    r=tap(f"select source_id,ra,dec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,parallax,parallax_error,pmra,pmdec,ruwe,phot_variable_flag,phot_variable_best_class,distance(point({ra},{dec}),point(ra,dec))*3600 as sep from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({ra},{dec},{235/3600.})) and phot_g_mean_mag<18.5")
    if isinstance(r,str): print(t,'ERR',r[:200]); continue
    r['source_id']=r.source_id.astype('int64'); have=set(C.NB[C.NB.tic==t].source_id); q=r[~r.source_id.isin(have)].copy(); q['tic']=t; out.append(q); b=r.sort_values('phot_g_mean_mag').head(3); print(C.NAME[t],t,f"list reached {m:.0f}\", new {len(q)}; brightest within 235\":",', '.join(f"G {a.phot_g_mean_mag:.1f} at {a.sep:.0f}\"" for a in b.itertuples()),flush=True)
pd.concat(out).to_csv(C.O+'wide.csv',index=False)
