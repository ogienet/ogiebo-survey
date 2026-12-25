import sys, os; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from lc import phase
aper=pd.read_csv(O+'aper.csv'); q=NB[(NB.sep>.2)&(NB.sep<12.5)].sort_values(['tic','sep']); near=pd.concat([pd.read_csv(f'{O}near_{t}.csv') for t in ORD]).set_index('sid')
from extract import tmag
for r in q.itertuples():
    f=f'{O}{r.source_id}_EPOCH_PHOTOMETRY.dat'; g=GR.loc[r.tic]; P,T0,D=EP[r.tic]; dT=aper[(aper.tic==r.tic)&(aper.r==1.0)].cor.iloc[0]; fT=near.loc[r.source_id].f if r.source_id in near.index else np.nan
    line=f"{NAME[r.tic]} {r.tic} neighbour {r.source_id} {r.sep:.1f}\" G {r.phot_g_mean_mag:.2f}: TESS light {fT:.3f} of target, needs {dT/fT:.0f}% dip;" 
    if r.source_id in near.index: n=near.loc[r.source_id]; line+=f" TESS own dimming {n.dim/n.f:+.1f}+-{n.edim/n.f:.1f}%;"
    if os.path.exists(f) and os.path.getsize(f)>900:
        d=pd.read_csv(f)[['g_obs_time','g_flux','g_flux_error']].dropna().to_numpy(float); t=d[:,0]+2455197.5-2457000; y=d[:,1]/np.median(d[:,1]); ph=np.abs(phase(t,P,T0)); i=ph<.42*D/24; o=ph>.6*D/24; s=1.4826*np.median(np.abs(y[o]-np.median(y[o]))); e=np.maximum(d[:,2]/np.median(d[:,1]),s); v=100*(1-y[i]/np.median(y[o])); w=1/(100*e[i])**2; line+=f" Gaia resolved G in dip (n={i.sum()}): "+(f"{(w*v).sum()/w.sum():+.1f}+-{1/np.sqrt(w.sum()):.1f}%  [{', '.join(f'{a:.1f}' for a in v)}]" if i.sum() else 'no epoch in dip')
    else: line+=' no Gaia epoch file'
    print(line)
