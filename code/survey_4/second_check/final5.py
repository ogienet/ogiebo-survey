import json, numpy as np, pandas as pd
B='/home/claude/skeptic8/'; T=pd.read_csv(B+'targets_ref.csv'); D=pd.read_csv(B+'gaia/neighbours.csv'); E=json.load(open(B+'out/ebv.json')); ms=pd.read_csv(B+'gaia/ctl_ms.csv'); ms['MG']=ms.phot_g_mean_mag+5*np.log10(ms.parallax/100)
print('could the star be two equal stars? fraction of nearby single stars of the same colour at least as faint as each half would have to be')
for t in T.itertuples():
    d=D[(D.tic==t.tic)&(D.source_id==t.gaia_dr4)].iloc[0]; e=E[str(t.tic)]; MG=d.phot_g_mean_mag+5*np.log10(d.parallax/100)-2.6*e; c=d.bp_rp-1.3*e
    k=ms[np.abs(ms.bp_rp-c)<0.03]; k=k[(k.MG<np.median(k.MG)+2)]; med=np.median(k.MG); f=np.mean(k.MG>=MG+0.753)
    # 5-minute folded precision
    F=np.load(f'{B}out/{t.tic}_fold.npy',allow_pickle=True); w=0
    for a in F: a=a.astype(float); q=np.abs(a[:,0])<t.duration_h/48; w+=np.sum(1/a[q,2]**2)
    print(f"{t.tic}: M_G-ridge {MG-med:+.2f}; each half {MG+0.753-med:+.2f}; fraction {100*f:.1f}% of {len(k)};  in-transit mean flux precision {1e6/np.sqrt(w):.0f} ppm")
