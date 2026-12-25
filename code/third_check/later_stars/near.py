import sys, urllib.request, time, os; sys.path.insert(0,'/home/claude/skeptic3/code16'); sys.dont_write_bytecode=True
from cfg16 import *
q=NB[(NB.sep>.2)&(NB.sep<12.5)].sort_values(['tic','sep']); g=GR
for r in q.itertuples():
    ra,dec,_=TG[r.tic]; t=g.loc[r.tic]; dE=(r.ra-t.ra)*np.cos(np.radians(dec))*3600; dN=(r.dec-t.dec)*3600; print(f"{NAME[r.tic]} {r.tic}: {r.source_id} sep {r.sep:.1f}\" (E {dE:+.1f} N {dN:+.1f}) G {r.phot_g_mean_mag:.2f} (target {t.phot_g_mean_mag:.2f}) BP-RP {r.bp_rp:.2f} plx {r.parallax:.2f}+-{r.parallax_error:.2f} (target {t.parallax:.2f}) pm {r.pmra:.1f},{r.pmdec:.1f} (target {t.pmra:.1f},{t.pmdec:.1f}) RUWE {r.ruwe:.2f} var {r.phot_variable_flag} {r.phot_variable_best_class}",flush=True)
if len(sys.argv)>1:
    for r in q[q.phot_g_mean_mag<19.8].itertuples():
        f=f'{O}{r.source_id}_EPOCH_PHOTOMETRY.dat'
        if os.path.exists(f): continue
        u=f"https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&ID=Gaia+DR4+{r.source_id}&RELEASE=Gaia+DR4&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD"
        for k in range(3):
            try: b=urllib.request.urlopen(u,timeout=100).read(); open(f,'wb').write(b); print('got',r.tic,r.source_id,len(b),flush=True); break
            except Exception as e: print('retry',r.source_id,str(e)[:80],flush=True); time.sleep(3)
