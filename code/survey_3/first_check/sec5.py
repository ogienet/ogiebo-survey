import pandas as pd, numpy as np, hashlib
X=pd.read_csv('work/table_final.csv').set_index('tic'); F=pd.read_csv('work/finalists.csv',dtype={'dr4':'int64'}).drop_duplicates('tic').set_index('tic'); X['dr4']=F.dr4.reindex(X.index)
def pe(v,e,nd): return f"{v:.{nd}f}({int(round(e*10**nd))})"
main=X[X.main].sort_values('P'); t1=['| TIC | RA (deg) | Dec (deg) | T mag | Period (days) | Mid-transit (BJD − 2,457,000) | TESS sectors |','|---|---|---|---|---|---|---|']
for t,d in main.iterrows(): t1.append(f"| {t} | {d.ra:.5f} | {d.dec:+.5f} | {d['T']:.2f} | {pe(d.P,d.eP,7)} | {pe(d.Tc-2457000,d.eTc,5)} | {int(d.nsec)} |".replace('+','+').replace('-','−'))
t2=['| TIC | Distance (pc) | Star temp. (K) | Star radius (R☉) | Rp/R★ | Impact parameter | Planet radius (RJup) | Duration (h) | Planet temp. (K) |','|---|---|---|---|---|---|---|---|---|']
for t,d in main.iterrows(): t2.append(f"| {t} | {d.dist:.0f} | {d.Teff:.0f} | {d.Rs:.2f} ± {d.eRs:.2f} | {d.k:.4f} ± {d.ek:.4f} | {d.b:.2f} ± {d.eb:.2f} | {d.Rp:.2f} ± {d.eRp:.2f} | {d['T14']:.2f} ± {d.eT14:.2f} | {d.Teq:.0f} |")
s=f"""## 5. The candidates

All 14 candidates are about as large as Jupiter or larger, with radii from {main.Rp.min():.1f} to {main.Rp.max():.1f} Jupiter radii, and circle their stars in {main.P.min():.2f} to {main.P.max():.1f} days. The stars lie {round(main.dist.min(),-1):.0f} to {round(main.dist.max(),-1):.0f} parsecs away and sit at or beyond the faint limit of the main TESS planet search.

**Table 2. Positions and timing.** Digits in parentheses are the uncertainty in the last places. Each period and mid-transit time comes from a straight-line fit to one measured time per TESS sector.

{chr(10).join(t1)}

**Table 3. Stars and planets.** Star values are from Gaia DR4. Star radius errors include a 4% systematic term ([Tayar et al. 2022](https://arxiv.org/abs/2012.07957)). One Jupiter radius is 71,492 km. Planet temperatures assume no reflection and full heat circulation.

{chr(10).join(t2)}

The TESS Input Catalog gives slightly larger radii for these stars, by 5% in the median, which would make the planets larger by the same amount. For TIC 14826370 the difference is 23%.

**What to know about single stars.**

- **TIC 165157353** is the most distorted case and the largest planet, at 1.6 Jupiter radii. It returned in eight TESS sectors from 2020 to 2026.
- **TIC 393946979** is the best tested. The dip appears in six TESS sectors, in all three ZTF colors and in Gaia, and the nearest neighbor is 42 arcseconds away and very faint.
- **TIC 14826370** is the weakest of the 14. Its companion could still be a small star.
- **TIC 252953399** has too few ZTF points in the dip to test its color.
- **TIC 156784318** and **TIC 10059391** have usable data from only two TESS sectors.
- **TIC 459766716** has a faint red companion star 3.1 arcseconds away. Gaia separates the two and sees the dip on the brighter one.
- **TIC 252905402** has begun to evolve off the main sequence and has an equally bright neighbor 9.2 arcseconds away.
- **TIC 400409254**, **TIC 257063503**, **TIC 406537067** and **TIC 459766716** supply less than a quarter of the light in their TESS pixels. Their sizes rest on ZTF and Gaia alone.
- **TIC 406537067** is also about 0.4 magnitudes brighter than a single star of its color should be. An unseen companion star could cause this.
"""
fn='/home/claude/paper/sec5.md'; open(fn,'w').write(s); print(s); print(len(s), hashlib.sha256(open(fn,'rb').read()).hexdigest())
