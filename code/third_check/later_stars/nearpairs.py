# do the Gaia-resolved neighbours dim at the target's dip times?  hours-apart pairs, own noise
import sys, os; sys.path.insert(0,'/home/claude/skeptic3/code16'); from pairs import *
ap=pd.read_csv(O+'aper.csv') if os.path.exists(O+'aper.csv') else None; near=pd.concat([pd.read_csv(f'{O}near_{t}.csv') for t in ORD if os.path.exists(f'{O}near_{t}.csv')]).set_index('sid')
for t in ORD:
    q=NB[(NB.tic==t)&(NB.sep>.2)].sort_values('sep'); g=GR.loc[t]; dec=TG[t][1]
    for r in q.itertuples():
        f=f'{O}{r.source_id}_EPOCH_PHOTOMETRY.dat'
        if not os.path.exists(f): continue
        fT=near.loc[r.source_id].f if r.source_id in near.index else np.nan; dT=ap[(ap.tic==t)&(ap.r==1.0)].cor.iloc[0]; dE=(r.ra-g.ra)*np.cos(np.radians(dec))*3600; dN=(r.dec-g.dec)*3600; x=pairs(t,'g',load_g(t,f)); n=near.loc[r.source_id] if r.source_id in near.index else None
        print(f"{t}: neighbour {r.source_id} {r.sep:.1f}\" (E {dE:+.1f}, N {dN:+.1f}) G {r.phot_g_mean_mag:.2f}, TESS light {fT:.3f} of target: needs {dT/fT:.0f}%"+(f" | TESS own {n.dim/n.f:+.1f}+-{n.edim/n.f:.1f}%" if n is not None else '')+(f" | Gaia own {x[0]:+.2f}+-{x[1]:.2f}% from {x[2]} passages: "+' '.join(f"{a[1]:+.2f}h:{a[2]:+.2f}({a[3]:.2f})" for a in x[5]) if x else ' | Gaia: no in-dip passage with a visit mate'),flush=True)
