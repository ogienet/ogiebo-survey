import sys; sys.path.insert(0,'/home/claude/skeptic8/code'); sys.path.insert(0,'/home/claude/skeptic9/code'); sys.dont_write_bytecode=True
sys.path.insert(0,'/home/claude/gbulk'); from near import near   # ESA's bulk files: the archive's query service is unsteady today
import cfg16 as C, pandas as pd, numpy as np, time
out=[]
import concurrent.futures as cf
def one(t): ra,dec,sid=C.TG[t]; return t,near(ra,dec,235.,COL.split(','))
COL='source_id,ra,dec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,parallax,parallax_error,pmra,pmdec,ruwe,phot_variable_flag,phot_variable_best_class'
with cf.ThreadPoolExecutor(6) as ex: Q=dict(ex.map(one,C.ORD))
for t in C.ORD:
    ra,dec,sid=C.TG[t]; m=C.NB[C.NB.tic==t].sep.max()
    r=Q[t]
    if isinstance(r,str): print(t,'ERR',r[:200]); continue
    r['source_id']=r.source_id.astype('int64'); have=set(C.NB[C.NB.tic==t].source_id); q=r[~r.source_id.isin(have)].copy(); q['tic']=t; out.append(q); b=r.sort_values('phot_g_mean_mag').head(3); print(C.NAME[t],t,f"list reached {m:.0f}\", new {len(q)}; brightest within 235\":",', '.join(f"G {a.phot_g_mean_mag:.1f} at {a.sep:.0f}\"" for a in b.itertuples()),flush=True)
pd.concat(out).to_csv(C.O+'wide.csv',index=False)
