import sys; sys.path.insert(0,'/home/claude/skeptic2/code')
import pandas as pd, numpy as np, urllib.request, re, concurrent.futures as cf, os, json
B='/home/claude/skeptic2/'; T=pd.read_csv(B+'targets_ref.csv'); D=pd.read_csv(B+'gaia/neighbours.csv'); R=pd.read_csv(B+'gaia/tab_all_source_rvs.csv').set_index('source_id')
def dust(t):
    for k in range(3):
        try:
            s=urllib.request.urlopen(f"https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr={t.ra:.4f}+{t.dec:+.4f}+equ+j2000".replace('+-','+-'),timeout=60).read().decode()
            m=re.findall(r'<meanValueSandF>\s*([\d.]+)',s); return t.tic,float(m[0]) if m else s[:200]
        except Exception as e: er=str(e)
    return t.tic,er
f=B+'out/ebv.json'
if os.path.exists(f): E={int(k):v for k,v in json.load(open(f)).items()}
else:
    with cf.ThreadPoolExecutor(4) as ex: E=dict(ex.map(dust,T.itertuples()))
    json.dump(E,open(f,'w'))
ms=pd.read_csv(B+'gaia/ctl_ms.csv'); ms['MG']=ms.phot_g_mean_mag+5*np.log10(ms.parallax/100)
rc=pd.read_csv(B+'gaia/ctl_rverr.csv'); rc['n1']=rc.radial_velocity_single_error*np.sqrt(rc.rv_nb_transits/40.)
def ridge(c):
    k=ms[(np.abs(ms.bp_rp-c)<0.03)]; k=k[k.MG>np.median(k.MG)-2]; k=k[k.MG<np.median(k.MG)+1.5]; return np.percentile(k.MG,[5,16,50,84,95])
for t in T.itertuples():
    d=D[(D.tic==t.tic)&(D.source_id==t.gaia_dr4)].iloc[0]; ebv=E.get(t.tic)
    if not isinstance(ebv,float): print(t.tic,'dust',ebv); ebv=0.05
    out=[]
    for e in (0.0,ebv):
        MG=d.phot_g_mean_mag+5*np.log10(d.parallax/100)-2.6*e; c=d.bp_rp-1.3*e; r=ridge(c); out.append((MG,c,MG-r[2],(np.sum((np.abs(ms.bp_rp-c)<0.03)&(ms.MG<MG)&(ms.MG>MG-2.5))/np.sum(np.abs(ms.bp_rp-c)<0.03))))
    r=ridge(out[1][1]); 
    q=R.reindex([t.gaia_dr4]).iloc[0]; e1=d.radial_velocity_error*np.sqrt(d.rv_nb_transits/40.) if np.isfinite(d.radial_velocity_error) else np.nan; gm=q.grvs_mag
    k=rc[(np.abs(rc.grvs_mag-gm)<0.12)&(np.abs(rc.teff-d.teff)<400)]; pct=100*np.mean(k.n1<e1) if len(k)>10 else np.nan
    print(f"TIC {t.tic} E(B-V)={ebv:.3f} (GSP-Phot AG={d.ag:.2f}) MG0={out[1][0]:.2f} col0={out[1][1]:.2f}; dM vs ridge: no dust {out[0][2]:+.2f}, SFD {out[1][2]:+.2f} mag (ridge 5-95%: {r[0]-r[2]:+.2f}..{r[4]-r[2]:+.2f}; brighter-than frac {out[1][3]:.2f}) | RVerr={d.radial_velocity_error if np.isfinite(d.radial_velocity_error) else -1:.2f} GRVS={gm:.2f} n={d.rv_nb_transits} pctile among {len(k)} controls={pct:.0f}% (median {np.median(k.n1) if len(k) else np.nan:.2f})")
