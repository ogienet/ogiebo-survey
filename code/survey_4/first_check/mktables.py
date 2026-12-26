# tables 7 to 9 of the note, from the result files (no number typed by hand except the odds, copied from north_candidates.csv of the laptop)
import sys, numpy as np, pandas as pd
MN='−'; HY='‑'
def paren(v,e,two=False):
    nd=int(np.ceil(-np.log10(e))); lead=e*10**nd; nd+=1 if (two or lead<3) else 0; return f"{v:.{nd}f}({int(round(e*10**nd))})"
def sg(v,n=0): r=f"{abs(v):.{n}f}"; return (MN if v<0 and float(r)!=0 else '')+r
T=pd.read_csv('/home/claude/np2/table16.csv').set_index('tic'); W=set(int(x) for x in open('/home/claude/np2/weak.txt').read().split()) if __import__('os').path.exists('/home/claude/np2/weak.txt') else set()
ODDS={27909455:(98.5,84.0),314034330:(99.7,97.5),288128184:(99.5,97.7),154823289:(97.8,90.5),405610537:(96.1,81.2),240795337:(99.8,99.4),233954563:(99.3,95.6),162178540:(98.2,95.9),429693001:(99.9,99.7),190477090:(97.5,87.9),154488592:(95.8,89.7),123449126:(96.3,81.7),24790287:(99.9,99.8),278858685:(94.5,84.0),338166921:(98.0,95.1),444624846:(99.7,95.7),25034331:(96.6,78.1)}
_n=pd.read_csv('/home/claude/np2/work/final3.csv').set_index('tic').nt; T['nsec']=[int(_n[t]) for t in T.index]   # sectors in the straight-line fit of the period
ORDER=sorted([t for t in T.index if t not in W],key=lambda t:T.P[t])+sorted([t for t in T.index if t in W],key=lambda t:T.P[t]); NUM={t:41+i for i,t in enumerate(ORDER)}; NAME={t:f'Ogiebo-{NUM[t]}' for t in ORDER}; nm=lambda t:NAME[t].replace('-',HY)
od=lambda v:'>99' if v>=99.5 else str(int(v+0.4999))
def small(S2=True):
    Mm=np.array([.075,.08,.085,.09,.10,.11,.13,.15,.17,.20,.25,.30,.40,.50,.60]); Rr=np.array([.097,.103,.108,.114,.126,.137,.159,.179,.198,.224,.267,.31,.385,.48,.58]); MTm=np.array([15.9,14.9,14.3,13.75,13.05,12.75,12.25,11.85,11.5,11.05,10.45,9.95,9.05,8.25,7.3])
    Q=pd.read_csv('/home/claude/skeptic5/data/small.csv').drop_duplicates('tic',keep='last').set_index('tic'); o={}
    for t in ORDER:
        d=T.loc[t]; ms=float(np.interp(d.Rp/9.731,Rr,Mm)); MJ=ms*1047.6; mass=((MJ-d.M)**2-(1-d.M)**2)/d.eM**2; sec=0
        if t in Q.index:
            q=Q.loc[t]; x=q.pred/100; x=x/(1-x); MT0=float(np.interp(q.m,Mm,MTm))+2.5*np.log10(x); y=10**(-.4*(np.interp(ms,Mm,MTm)-MT0)); p=100*y/(1+y); sec=((p-q.s)**2-q.s**2)/q.es**2
        c=mass+(sec if np.isfinite(sec) else 0); o[t]=float(np.sign(c)*np.sqrt(abs(c)))
    return o
def hidden(f='/home/claude/skeptic5/data/fine.csv'):
    d=pd.read_csv(f); return d
def tables(HP):
    S=small(); r3=["| Name | TIC | RA (deg) | Dec (deg) | T mag | Period (days) | Mid-transit (BJD − 2,457,000) | TESS sectors |","| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for t in ORDER: r=T.loc[t]; r3.append(f"| {nm(t)} | {t} | {r.ra:.5f} | {'+' if r.dec>=0 else MN}{abs(r.dec):.5f} | {r['T']:.2f} | {paren(r.P,r.eP)} | {paren(r.Tc-2457000,r.eTc,True)} | {int(r.nsec)} |")
    r4=["| Name | Distance (pc) | Star temp. (K) | Star radius (R☉) | Rp/R★ | Impact parameter | Planet radius (RJup) | Duration (h) | Planet temp. (K) |","| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    p2=lambda v,e,n:f"{v:.{n}f}({int(round(e*10**n))})"
    for t in ORDER: r=T.loc[t]; r4.append(f"| {nm(t)} | {r.dist:.0f} | {r.Teff:.0f} | {p2(r.Rs,r.eRs,2)} | {p2(r.k,r.ek,4)} | {p2(r.b,r.eb,2)} | {p2(r.Rp,r.eRp,2)} | {p2(r.T14,r.eT14,2)} | {r.Teq:.0f} |")
    r5=["| Name | From tides | From Gaia spectra | Combined | Upper limit (3σ) | Planet vs. small star (σ) | Planet vs. hidden pair (Δχ²) | Planet odds (%) | Cautious odds (%) |","| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for t in ORDER:
        r=T.loc[t]; a=f"{sg(r.Mt)} ± {r.eMt:.0f}" if pd.notna(r.eMt) else '—'; b=f"{sg(r.Mv)} ± {r.eMv:.0f}" if pd.notna(r.eMv) else '—'; r5.append(f"| {nm(t)} | {a} | {b} | {sg(r.M)} ± {r.eM:.0f} | {r.lim3:.0f} | {sg(S[t],1)} | {sg(HP[t],0)}{' (weak)' if t in W else ''} | {od(ODDS[t][0])} | {od(ODDS[t][1])} |")
    return '\n'.join(r3),'\n'.join(r4),'\n'.join(r5),S
