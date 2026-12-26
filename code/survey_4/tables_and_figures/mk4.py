# tables 7 to 9 of the note, from the result files (no number typed by hand except the odds, copied from north_candidates.csv of the laptop)
import sys, numpy as np, pandas as pd
MN='−'; HY='‑'
def paren(v,e,two=False):
    nd=int(np.ceil(-np.log10(e))); lead=e*10**nd; nd+=1 if (two or lead<3) else 0; nd-=1 if int(round(e*10**nd))>=100 else 0; return f"{v:.{nd}f}({int(round(e*10**nd))})"
def sg(v,n=0): r=f"{abs(v):.{n}f}"; return (MN if v<0 and float(r)!=0 else '')+r
DROP=[453353493]   # reported first by Brzozowiec (2026), so it gets no number
T=pd.read_csv('/home/claude/s4/table27.csv').set_index('tic').drop(index=DROP); W=set(int(x) for x in open('/home/claude/s4/weak4.txt').read().split()) if __import__('os').path.exists('/home/claude/s4/weak4.txt') else set()
ODDS={378293255: (100.0, 100.0), 13389037: (99.8, 98.8), 305859183: (94.9, 75.5), 249674160: (98.6, 91.8), 341873250: (99.8, 99.2), 418291693: (99.6, 95.4), 407572708: (99.0, 94.9), 377977800: (99.9, 99.7), 188312369: (99.7, 98.6), 314208677: (100.0, 99.4), 383674218: (92.0, 72.7), 404714620: (97.6, 90.4), 285879503: (99.6, 78.1), 290082493: (96.6, 88.9), 453353493: (99.1, 95.5), 431425445: (99.8, 96.1), 198146616: (98.7, 93.0), 147897925: (96.5, 89.3), 358825071: (98.3, 86.6), 428773526: (94.2, 80.9), 379632242: (97.4, 80.7), 2047384039: (97.1, 79.8), 428776001: (93.6, 78.7), 427588058: (94.6, 75.6), 427585725: (94.2, 74.6), 255875708: (92.7, 73.2), 325056068: (95.5, 72.1), 148932571: (94.9, 72.0)}
_n=pd.concat([pd.read_csv(f'/home/claude/{b}/work/final3.csv') for b in ('np','np2')]).drop_duplicates('tic').set_index('tic').nt; T['nsec']=[int(_n[t]) for t in T.index]   # sectors in the straight-line fit of the period
ORDER=sorted([t for t in T.index if t not in W],key=lambda t:T.P[t])+sorted([t for t in T.index if t in W],key=lambda t:T.P[t]); NUM={t:57+i for i,t in enumerate(ORDER)}; NAME={t:f'Ogiebo-{NUM[t]}' for t in ORDER}; nm=lambda t:NAME[t].replace('-',HY)
od=lambda v:'>99' if v>=99.5 else str(int(v+0.4999))
def small(S2=True):
    Mm=np.array([.075,.08,.085,.09,.10,.11,.13,.15,.17,.20,.25,.30,.40,.50,.60]); Rr=np.array([.097,.103,.108,.114,.126,.137,.159,.179,.198,.224,.267,.31,.385,.48,.58]); MTm=np.array([15.9,14.9,14.3,13.75,13.05,12.75,12.25,11.85,11.5,11.05,10.45,9.95,9.05,8.25,7.3])
    Q=pd.concat([pd.read_csv(f'/home/claude/{d}/data/small.csv') for d in ('skeptic7','skeptic9')]).drop_duplicates('tic',keep='last').set_index('tic'); o={}
    for t in ORDER:
        d=T.loc[t]; ms=float(np.interp(d.Rp/9.731,Rr,Mm)); MJ=ms*1047.6; mass=((MJ-d.M)**2-(1-d.M)**2)/d.eM**2; sec=0
        if t in Q.index:
            q=Q.loc[t]; x=q.pred/100; x=x/(1-x); MT0=float(np.interp(q.m,Mm,MTm))+2.5*np.log10(x); y=10**(-.4*(np.interp(ms,Mm,MTm)-MT0)); p=100*y/(1+y); sec=((p-q.s)**2-q.s**2)/q.es**2
        c=mass+(sec if np.isfinite(sec) else 0); o[t]=float(np.sign(c)*np.sqrt(abs(c)))
    return o
def hidden():
    d=pd.concat([pd.read_csv(f'/home/claude/{x}/data/fine.csv') for x in ('skeptic7','skeptic9')]); return d.groupby('tic').tot2.min().to_dict()
SHOW={2047384039:315156720}   # the TESS catalog marks 2047384039 as a duplicate entry of this number
def tables(HP):
    S=small(); r3=["| Name | TIC | RA (deg) | Dec (deg) | T mag | Period (days) | Mid-transit (BJD − 2,457,000) | TESS sectors |","| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for t in ORDER: r=T.loc[t]; r3.append(f"| {nm(t)} | {SHOW.get(t,t)} | {r.ra:.5f} | {'+' if r.dec>=0 else MN}{abs(r.dec):.5f} | {r['T']:.2f} | {paren(r.P,r.eP)} | {paren(r.Tc-2457000,r.eTc,True)} | {int(r.nsec)} |")
    r4=["| Name | Distance (pc) | Star temp. (K) | Star radius (R☉) | Star mass (M☉) | Rp/R★ | Impact parameter | Planet radius (RJup) | Duration (h) | Planet temp. (K) |","| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    p2=lambda v,e,n:f"{v:.{n}f}({int(round(e*10**n))})"
    for t in ORDER: r=T.loc[t]; r4.append(f"| {nm(t)} | {r.dist:.0f} | {r.Teff:.0f} | {p2(r.Rs,r.eRs,2)} | {p2(r.Ms,r.eMs,2)} | {p2(r.k,r.ek,4)} | {p2(r.b,r.eb,2)} | {p2(r.Rp,r.eRp,2)} | {p2(r.T14,r.eT14,2)} | {r.Teq:.0f} |")
    r5=["| Name | From tides | From Gaia spectra | Combined | Upper limit (3σ) | Planet vs. small star (σ) | Planet vs. hidden pair (Δχ²) | Planet odds (%) | Cautious odds (%) |","| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for t in ORDER:
        r=T.loc[t]; a=f"{sg(r.Mt)} ± {r.eMt:.0f}" if pd.notna(r.eMt) else '—'; b=f"{sg(r.Mv)} ± {r.eMv:.0f}" if pd.notna(r.eMv) else '—'; r5.append(f"| {nm(t)} | {a} | {b} | {sg(r.M)} ± {r.eM:.0f} | {r.lim3:.0f} | {sg(S[t],1)} | {sg(HP[t],1 if 6.5<HP[t]<9.5 else 0)}{' (weak)' if t in W else ''} | {od(ODDS[t][0])} | {od(ODDS[t][1])} |")
    return '\n'.join(r3),'\n'.join(r4),'\n'.join(r5),S
