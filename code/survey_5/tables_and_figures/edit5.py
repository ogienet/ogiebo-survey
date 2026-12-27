"""the parts of paper V that need judgement: notes on single stars, set-aside signals, credits, references. Numbers come from the result files where they can. Writes edit.json for hand5.py"""
import sys,json,re,os,glob; sys.path.insert(0,'/home/claude/v5'); os.chdir('/home/claude/v5')
import numpy as np,pandas as pd, facts5 as FA; from facts5 import X,M,T,W,S,HP,lst,word; import star5 as ST; from scipy.stats import chi2 as C2
AX='https://arxiv.org/abs/'; Z='https://doi.org/10.5281/zenodo.'; cap=lambda s:s[0].upper()+s[1:]; num=lambda n:word(n) if n<=12 else str(n); MN='−'
R=json.load(open('round.json')); N=X['N']; t5=ST.t5; F=ST.F; F6=ST.F6; O=M.ORDER; inn=lambda *L:[t for t in L if t in O]; solid=[t for t in O if t not in W]
def sg(v,n=0): r=f'{abs(v):.{n}f}'; return (MN if v<0 and float(r)!=0 else '')+r
E={}
# ---- abstract, tests and steps
E['abs_credit']='We know of no earlier report of any of them, but could not read deposits on Zenodo from after December 25.'
_t=X['tight'][0]; E['abs_best']=f"The tightest limit is that of @{_t[0]}@ (TIC {_t[0]}), {_t[1]} Jupiter masses."
TN=['','','twenty','thirty','forty','fifty','sixty','seventy','eighty','ninety']; ww=lambda n:word(n) if n<=20 else TN[n//10]+(f'-{word(n%10)}' if n%10 else '') if n<100 else str(n); Cn=lambda n:cap(ww(n)); bynum=lambda L:sorted(L,key=M.NUM.get)
import counts5 as C5
lapS={}; cl={}
c=pd.read_csv('toi_cloud.csv')
for t,f,p in zip(c.tic,c.found,c.passed): a=cl.setdefault(int(t),[0,0]); a[0]|=int(bool(f)); a[1]|=int(bool(p))
for w in open('toi_laptop.txt').read().split(): t,v=w.split(':'); a=lapS.setdefault(int(t),[0,0]); a[0]|=int(v[0]); a[1]|=int(v[1])
k=lambda D:(len(D),sum(v[0] for v in D.values()),sum(v[1] for v in D.values())); a,b=k(lapS),k(cl); al=C5.toi()
E['toi_note']=f"In the ten fields of Survey III, which lie closer to the Milky Way, it found {a[1]} of {a[0]}, and in the others {b[1]} of {b[0]} ({a[0]+b[0]-al[0]} stars are in both groups). So the search missed {al[0]-al[1]} of the {al[0]}, the cuts dropped {al[1]-al[2]} more, and together they lose {'more than half' if .5<1-al[2]/al[0]<.6 else 'CHECK'} of the listed planets."
miss=[int(t) for t,v in R['W'].items() if v=='' and t not in R['O']]; E['odds_missing']='' if not miss else f", except for TIC {' and '.join(map(str,miss))}, where no TESS sector gives a usable measurement of how much of the light belongs to the star"
good=[int(t) for t in R['good']]; E['steps_result']=f"{Cn(N)} of the {len(good)} passed the eight tests, and we know of no earlier report of them. They are the candidates of this paper."
E['round_note']=''
# ---- hidden pair
E['hot']=''
g6={t:F6[(F6.tic==t)&(F6.fT>=.5)] for t,_ in X['two_thirds']}; z=[100*(g.loc[g.tot2.idxmin()].Rc/T.Rp[t]-1) for t,g in g6.items() if len(g)]; E['twothirds_size']=(f'up to {max(z):.0f}%' if z and max(z)>=1 else 'no') if z else ''
hs=[(t,F[F.tic==t].loc[F[F.tic==t].tot.idxmin()]) for t in solid]; hs=[(t,g) for t,g in hs if g.tot<9]
E['hidden_planet']=('None of the solid candidates allows this.' if not hs else f"Among the solid candidates only the {'dip' if len(hs)==1 else 'dips'} of {lst([t for t,_ in hs])} would allow it. The planet would then have a radius of about {' and '.join(f'{g.Rc:.1f}' for t,g in hs)} Jupiter radii"+('' if len(hs)==1 else ', in this order')+'.')
# ---- masses
s3=dict(X['star3']); neg=[t for t,v in s3.items() if v<0]; low=[t for t,v in s3.items() if 0<=v<2]
E['small3']=''
if neg: rest=min(v for t,v in FA.X['star3'] if v>=0); E['small3']=f"It prefers a planet too, by {rest:.1f}σ or more, except for {lst(neg)}. There it prefers a star, by {' and '.join(f'{-s3[t]:.1f}' for t in neg)}σ (Section 4)."
un=[t for t in O if S[t]<2 or s3.get(t,9)<2]; E['small_star']='' if not un else f" The case is least settled for {lst(un)}, where at least one of our two estimates prefers a planet by less than 2σ or not at all."
E['odds_check']=''   # filled by hand below
# ---- relation to other searches: signals of the automatic round that others had published first
KN=[t for t,v in R['W'].items() if v=='known']; OWN=[t for t,v in R['W'].items() if v=='own']; JU=[t for t,v in R['W'].items() if v=='judged']
json.dump(dict(known=KN,own=OWN,judged=JU,good=good,miss=miss),open('round_lists.json','w'))
if __name__=='__main__':
    print('known',KN); print('own',OWN); print('judged',JU); print('good',len(good),good); print('not in the list but good',[t for t in good if t not in O]); print({k:v for k,v in E.items()})
E2=json.load(open('edit.json')) if os.path.exists('edit.json') else {}
# ---- section 7: signals of our automatic round that others had published first
from cred5 import C as CR
al={int(t):v for t,v in R['W'].items()}; kn=[t for t in CR if t in al]; g=lambda n:[t for t in CR if CR[t][0]==n and t in al]
P1='https://www.alphaxiv.org/abs/2612.ogiebo-survey-55-giant-planet-candidates'; P4='https://www.alphaxiv.org/abs/2612.ogiebo-survey-iv-26-giant-planet-candidates'; LW='https://www.lesswrong.com/posts/kdybMpcFJ5iwCDJsd/how-i-discovered-an-exoplanet-and-the-science-apocalypse'
tl=lambda L:', '.join(map(str,L[:-1]))+' and '+str(L[-1]) if len(L)>1 else str(L[0])
own=[t for t,v in al.items() if v=='own']; jud=[t for t,v in al.items() if v=='judged']; NM4={290082493:74,431425445:65,379632242:62,427588058:59,358825071:75,407572708:64,428776001:70,428773526:72,325056068:79,249674160:76}
ownn=sorted(NM4[t] for t in own)
E['relation']=f"""The automatic round left {len(al)} signals. {Cn(len(own))} of them are candidates of the second paper, Ogiebo-{', '.join(map(str,ownn[:-1]))} and {ownn[-1]}, and {num(len(jud))} more had been judged there. Another {num(len(kn))} had been published by others before us. They are a check on the search, and the credit belongs to these authors.

- TIC {tl(g('jonathanbreitg'))} are in the LessWrong post of [jonathanbreitg (2026)]({LW}).
- TIC 470889000, 249894493 and 408325268 are in the list of transit candidates from Gaia DR4 ([Binnenfeld et al. 2026]({AX}2612.03385); [Gaia Collaboration 2026]({AX}2612.15775)). For the last one that list gives 0.6331 days, and [Daniel (2026)]({Z}25209741) corrected this to 4.7220 days, the period that we find too. [Veiga (2026)]({Z}25390998) calls TIC 249894493 an eclipsing binary.
- Kim reported TIC 194530060 ([2026a]({Z}25491300)) and 99435196 ([2026b]({Z}25536206)), and [Aggarwal (2026)]({Z}24440416) TIC 155119397.
- TIC 115551601 is on SkyDex ([dhillonv10 2026](https://skydex.org/tic-115551601-01)).
- [Crockett (2026)]({Z}23934729) lists the signal of TIC 468784322 under the number of a neighboring star, and [Star Discovery AI (2026)]({Z}25315937) calls it an eclipsing binary.
- TIC 137391077 is a candidate of [Salinas et al. (2025)]({AX}2502.07542), with a period of 9.032 days where we find 8.971, and the RAVEN project lists it too ([Lafarga et al. 2026]({AX}2603.22597)). TIC 158563959 is a candidate of [Lastovka et al. (2026)]({AX}2610.28518), and the second paper gives both periods.
- TIC 401320412 ([2026a]({Z}24342152)) and 21015230 ([2026b]({Z}24620999)) are candidates of Benoit. The second paper already credits them.
- TIC 2052830512 and 741681034 are the TESS Objects of Interest TOI-5290.01 and TOI-5587.01. Our first look-up had missed them because the listed periods differ slightly.
- Didh had posted TIC 147759011 on the Planet Hunters TESS forum (Section 3).
- The TESS Ten Thousand lists of [Kostov et al. (2025)]({AX}2506.05631) call TIC 468905918 and 405682265 eclipsing binaries. TIC 468905918 passes all eight of our tests, with planet odds of 99%. So either those lists are wrong about it, or our tests can let an eclipsing binary through.
- For TIC 295301665 and 252932222 the Gaia DR4 list has a transit candidate with another period, 1.9057 and 2.4847 days. We find 8.0045 and 7.0820 days."""
# ---- stars hotter than the comparison stars: brightness has no say in the hidden-pair test
hot=[t for t in O if (F[F.tic==t].lum==0).all()]; E['hot']='' if not hot else f"For {lst(hot)} the star is hotter than the stars we compared it with, so its brightness had no say in this test."
# ---- notes on single stars (facts read off with star5.py; numbers filled in from the files)
from notes5 import season; LU=ST.LU; sh=ST.sh; D2=ST.D
NB={}
for l in open('nb5.out'):
    m=re.match(r'Ogiebo-\d+ (\d+) neighbor (\d+) ([\d.]+)" dG ([+-][\d.]+) would need (\d+)% \| parallax differs ([+-][\d.nan]+) sigma, motion ([\d.nan]+) mas/yr, ruwe ([\d.nan]+)(?: \| Gaia (\d+) points, scatter ([\d.]+)%, (\d+) in the dip: (-?[\d.nan]+) \+- ([\d.nan]+)%)?',l)
    if m: NB.setdefault(int(m[1]),[]).append(dict(sep=float(m[3]),dg=float(m[4]),need=int(m[5]),dplx=float(m[6]),dpm=float(m[7]),ruwe=float(m[8]),nin=int(m[11]) if m[11] else 0,dep=float(m[12]) if m[12] else np.nan,se=float(m[13]) if m[13] else np.nan))
sig=lambda t:T.loc[t]; NT=[]
def add(t,txt):
    if (all(x in O for x in t) if isinstance(t,(list,tuple)) else t in O): NT.append(txt)
from notes_text5 import build
build(globals())
E['notes']=NT
# ---- earlier reports, lists of raw dips, the checker's look, scaled errors
ZO='https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2110/4203176'
_kp=[int(t) for t in t5.index if (t5.FAIL.isna()[t] or t5.FAIL[t]=='') and int(t) in __import__('cred5').C]; assert set(_kp)=={99435196,147759011,468905918,470889000},_kp; KNOWNPASS=f"{cap(num(len(_kp)))} signals that passed all our tests turned out to have earlier reports: TIC {', '.join(str(t) for t in sorted(_kp)[:-1])} and {sorted(_kp)[-1]} (Section 7)."
E['earlier']=f"On December 26, 2026 we compared the signals with SkyDex, an open collection of astronomical finds, the confirmed planets in the NASA Exoplanet Archive, the candidate lists on ExoFOP and the Gaia DR4 planet candidates ([Binnenfeld et al. 2026]({AX}2612.03385); [Gaia Collaboration 2026]({AX}2612.15775)). We also used the collection of lists, papers and data deposits that the second paper describes. It holds 144,881 reports from 1,081 sources, and files from 843 Zenodo records up to December 23. The program that checks the author's surveys has read the tables in 1,375 Zenodo records from December 1 to 25, and none of the {N} stars is in them. Zenodo itself was not open to our programs this time, so newer records are not covered. We searched the Planet Hunters TESS forum for the star numbers of all candidates, and VizieR for entries close to each star. {KNOWNPASS} [Didh (2026)]({ZO}) had posted TIC 147759011 on the Planet Hunters TESS forum on December 14 (Pacific time), with the same period of 3.5729 days. None of the four has a number here. For the {N} candidates we know of no report of a planet or of a confirmed eclipsing binary. Many finds now appear first in code repositories, in forums and on personal websites, so we may have missed some."
KO=[t for t in O if t in (440633924,147759011,11736828,441636652,154452662,155999126,357497707,270360270,159978636,159096082)]
E['kostov']=f"{cap(num(len(KO)))} of the stars are among the 872,720 that [Kostov et al. (2025)]({AX}2506.05631) list for dips that a neural network flagged, without periods or further checks: {lst(KO)}."
fz=max(np.sqrt(t5.chi2t[t]/(t5.nt[t]-2)) for t in O if t5.nt[t]>2); E['t2_note']=f", by a factor of {fz:.1f} at most."
E['odds_check']="The odds seem to run high, though. In the second paper a signal with odds of 98.6% proved to be a pair of stars. So the larger number is the better guess."
CK='/home/claude/night/chk/out42/'; px=pd.read_csv(CK+'pixels.csv'); px['tic']=[int(x.split('-')[1]) for x in px['name']]; px=px[px.tic.isin(O)].set_index('tic'); el=pd.read_csv(CK+'second_look.csv'); el['tic']=[int(x.split('-')[1]) for x in el['name']]; el=el[el.tic.isin(O)].set_index('tic')
assert len(px)==N and (px.verdict=='our star').all() and len(el)==N,(len(px),len(el),[t for t in O if t not in px.index]); noel=[t for t in O if not np.isfinite(el.sigma[t])]; lowel=[t for t in O if el.sigma[t]<3.9]
E['lastlook']=f"A program that checks the finds of all the author's surveys repeated two tests with code of its own. On the raw TESS images it places the missing light on the candidate in all {N} cases, at {np.floor(px.sigma.min()):.0f}σ or better. It also finds the dips in light curves that another team made from the same images, those of ELEANOR ([Feinstein et al. 2019]({AX}1903.09152)), at {np.floor(el.sigma.drop(lowel).min()*10)/10:.0f}σ or better for {'all' if not lowel and not noel else f'{N-len(lowel)-len(noel)} of the {N}'}."+('' if not noel else f" There are no such light curves for {lst(noel)}.")+('' if not lowel else f" The {'other ' if noel else ''}exception is {lst(lowel)}, which gives little of the light in its pixels. There they show the dip at only {' and '.join(f'{el.sigma[t]:.1f}' for t in lowel)}σ.")+" We used these light curves in no fit."
# ---- appendix
REASON=dict(E2.get('_reason',{})); from reason5 import RE as REAS, OPEN as OP
odds={int(t):(100*v[0],100*v[1]) for t,v in R['O'].items()}; fr=pd.concat([pd.read_csv(f'/home/claude/{b}/work/final3.csv') for b in M.BASES]).drop_duplicates('tic',keep='last').set_index('tic'); setas=[t for t in good if t not in O]+[t for t in REAS if t not in good and t in fr.index]
assert all(t in REAS for t in setas),[t for t in setas if t not in REAS]
rows=['| TIC | Period (days) | Status | Reason |','| --- | --- | --- | --- |']+[f'| {t} | {fr.P[t]:.5f} | {REAS[t][0]} | {REAS[t][1]} |' for t in sorted(setas,key=lambda t:(['Published','Open','Rejected'].index(REAS[t][0]),t))]
unrep=[int(t) for t,v in al.items() if v=='']; rest=[t for t in unrep if t in odds and not(odds[t][0]>=89.5 and odds[t][1]>=69.5)]; hi=[t for t in rest if odds[t][0]>=79.5]; mid=[t for t in rest if 20<=odds[t][0]<79.5]; lo=[t for t in rest if odds[t][0]<20]
E['appendix']=f"""These signals went through the full tests but did not make the list. Published means that someone else reported the signal first.

{chr(10).join(rows)}

**Other open signals.** The other {len(unrep)-len([t for t in good if t in unrep])} signals without an earlier report had lower odds{' or none' if miss else ''}, and we did not follow them up. For {num(len(hi))} of them the odds are 80% or more, rounded to whole percent, but they miss the bar of 90% or the cautious bar of 70%: TIC {tl(sorted(hi))}. For {len(mid)} the odds are between 20% and 80%, and for {len(lo)} they are below 20%."""
# ---- what to observe first, conclusions, data, references
sol80=sorted([t for t in X['below80'] if t not in W],key=lambda t:T.lim3[t]); from notes5 import season
f3=sol80[:3]; se=[season(T.ra[t]) for t in f3]
_h=M.hidden(); _h=_h if isinstance(_h,dict) else dict(_h); f2=[353778520,357497707]; best=f3[0]; assert best==85426205 and set(f2)==set(f3[1:]); se2=[season(T.ra[t]) for t in f2]
_m=lambda t:float(X_HP[t]); X_HP={int(a):b for a,b in (X['HPall'] if 'HPall' in X else [])}
E['firsttargets']=f"{lst(f2)} should come first. Their mass limits are tight, {' and '.join(str(int(round(T.lim3[t]))) for t in f2)} Jupiter masses at 3σ, a planet fits better than a hidden pair by Δχ² of {' and '.join(f'{_m(t):.0f}' for t in f2)}, and their cautious odds are {' and '.join(f'{M.ODDS[t][1]:.0f}%' for t in f2)}. @{best}@ has the tightest limit, {int(round(T.lim3[best]))}, but there a hidden pair is only just disfavored. "+' '.join(f"@{t}@ is best seen from {a} to {b}." for t,(m,a,b) in zip(f2+[best],se2+[season(T.ra[best])]))
_nw=[t for t in X['below80'] if t in W]; TWK=f"{num(len(_nw))} of them weak, " if _nw else ''
nb=len(X['below80']); nw=X['weak']
E['conclusions']=f"""- A search of {C5.A['searched']/1e6:.1f} million light curves from the fields of the first paper, now for years of 2.2 to 10 days, found {N} giant planet candidates that pass eight tests with public data. We know of no earlier report of any of them, with the gap that Section 3 names. {cap(num(nw))} are weak. By our own cautious estimate about {(lambda x:num(max(1,int(round(x)))) if abs(x-int(x)-.5)>.15 else f'{num(int(x))} or {num(int(x)+1)}')((1-np.array([M.ODDS[t][1] for t in O])/100).sum())} of the {N} are not planets of the star we see.
- For {num(nb)} candidates, {TWK}the data exclude a star as the companion at 3σ, if it circles the star we see on a round orbit. None is confirmed as a planet.
- The new candidates have years that are common among known hot Jupiters, and tides hardly change their shape.
- The survey now has {81+N} numbered candidates (the number 10 is not used). For {73+N} of them we know of no earlier report. We invite observers to work with us on their masses."""
E['release']="The tables, light curves and code behind this paper are there too, as Data Release 5."
_r=lambda t:f'{T.Rp[t]:.2f}'
E['badsec']=f"In one TESS sector each of @353778520@ and @71214894@ the dip in the second check's photometry differs from that of the star's other sectors by more than 4σ. We left these two sectors, 84 and 47, out of the sizes. In sector 84 the light of @353778520@ varies by 11%, probably through scattered light. Of the 81 earlier candidates, two have such a sector: Ogiebo-60 (sector 15) and Ogiebo-79 (sector 17). Without it the size of Ogiebo-60 changes by only 0.01 Jupiter radii. That of Ogiebo-79 becomes 1.38 ± 0.08 instead of 1.32 ± 0.10."
E['versions']=f"**Versions.** Version 1 appeared on December 26, 2026. Version 2, of the same day, corrected the sizes of @353778520@ ({_r(353778520)} instead of 1.13 Jupiter radii) and @71214894@ ({_r(71214894)} instead of 1.17), and the values that follow from them. The fit of each had used one bad TESS sector (Section 3). It also added three published signals to the appendix. In version 3, of the same evening, the planet odds in Table 4 use the final masses, corrected for the offset of the Gaia spectra. Before, they had used rougher masses from the automatic round. No candidate was added or dropped."
ZR='[doi:10.5281/zenodo.%s](https://doi.org/10.5281/zenodo.%s)'; zr=lambda n:ZR%(n,n)
E['refs']=[
f'Aggarwal, K. 2026, occulta candidate catalogue. Zenodo, {zr(24440416)}',
f'Bellm, E. C., et al. 2019, Zwicky Transient Facility overview. [arXiv:1902.01932]({AX}1902.01932)',
f'Benoit, N. 2026a, PHANTOM candidate TIC 401320412. Zenodo, {zr(24342152)}',
f'Benoit, N. 2026b, PHANTOM candidate TIC 21015230. Zenodo, {zr(24620999)}',
f'Binnenfeld, A., et al. 2026, new transiting planet candidates from Gaia DR4, A&A, accepted. [arXiv:2612.03385]({AX}2612.03385)',
f'Carmichael, T. W. 2023, radii of transiting brown dwarfs. [arXiv:2212.02502]({AX}2212.02502)',
f'Correia, A. C. M. 2014, A&A, 570, L5. [doi:10.1051/0004-6361/201424733](https://doi.org/10.1051/0004-6361/201424733)',
f'Crockett, T. 2026, eumemic/exoplanets, catalog for the AJ paper. Zenodo, {zr(23934729)}',
f'Daniel 2026, TESS photometry of the new Gaia DR4 transiting-planet candidates. Zenodo, {zr(25209741)}',
f'Dawson, R. I., & Johnson, J. A. 2018, origins of hot Jupiters. [arXiv:1801.06117]({AX}1801.06117)',
f'dhillonv10 2026, planet candidate on SkyDex: [TIC 115551601](https://skydex.org/tic-115551601-01)',
f'Didh 2026, TIC 147759011, Planet Hunters TESS forum, December 14. [zooniverse.org](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2110/4203176)',
f'El-Badry, K., Rix, H.-W., & Heintz, T. M. 2021, a million binaries from Gaia eDR3, MNRAS, 506, 2269. [arXiv:2101.05282]({AX}2101.05282)',
f'Feinstein, A. D., et al. 2019, eleanor, light curves from the TESS full-frame images, PASP, 131, 094502. [arXiv:1903.09152]({AX}1903.09152)',
f'Gaia Collaboration 2026, Gaia DR4 exoplanet candidate catalogue. [arXiv:2612.15775]({AX}2612.15775)',
f'Han, T., & Brandt, T. D. 2023, AJ, 165, 71. [arXiv:2301.03704]({AX}2301.03704)',
f'Jing, Y., et al. 2025, half a million binary stars from LAMOST spectra, ApJS, 277, 15. [arXiv:2411.03994]({AX}2411.03994)',
f'jonathanbreitg 2026, How I discovered an Exoplanet & the science apocalypse. LessWrong, October 20. [lesswrong.com/posts/kdybMpcFJ5iwCDJsd]({LW})',
f'Kim 2026a, JJS-TR-SHH-K J001954.72+410532.7 (TIC 194530060). Zenodo, {zr(25491300)}',
f'Kim 2026b, JJS-TR-HI-K-2 J055704.10+681506.0 (TIC 99435196). Zenodo, {zr(25536206)}',
f'Kostov, V. B., et al. 2025, TESS Ten Thousand catalog of eclipsing binaries, ApJS, 279, 50. [arXiv:2506.05631]({AX}2506.05631)',
f'Kovács, G., Zucker, S., & Mazeh, T. 2002, box least squares. [arXiv:astro-ph/0206099]({AX}astro-ph/0206099)',
f'Kunimoto, M., et al. 2022, TESS faint star search. [arXiv:2112.02176]({AX}2112.02176)',
f'Lafarga, M., et al. 2026, RAVEN candidates. [arXiv:2603.22597]({AX}2603.22597)',
f'Lastovka, M., et al. 2026, transit search in the ULTRASAT fields. [arXiv:2610.28518]({AX}2610.28518)',
f'Masci, F. J., et al. 2019, ZTF data processing. [arXiv:1902.01872]({AX}1902.01872)',
f'Peyton, J. 2026a, The Ogiebo Survey: 55 giant planet candidates around faint TESS stars. alphaXiv, [2612.ogiebo-survey-55-giant-planet-candidates]({P1})',
f'Peyton, J. 2026b, The Ogiebo Survey IV: 26 giant planet candidates with years of one to seven days. alphaXiv, [2612.ogiebo-survey-iv-26-giant-planet-candidates]({P4})',
f'Ricker, G. R., et al. 2015, TESS. [arXiv:1406.0151]({AX}1406.0151)',
f'Roth, J. T., et al. 2026, the T16 planet hunt, ApJS, 284, 19. [arXiv:2604.18579]({AX}2604.18579)',
f'Salinas, H., et al. 2025, transit candidates in TESS full-frame images, MNRAS, 538, 2031. [arXiv:2502.07542]({AX}2502.07542)',
f'Santerne, A., et al. 2016, giant planets within 400 days of period from Kepler, A&A, 587, A64. [arXiv:1511.00643]({AX}1511.00643)',
f'Shporer, A. 2017, tides, beaming and reflection in light curves. [arXiv:1703.00496]({AX}1703.00496)',
f'Star Discovery AI 2026, eclipsing binary stars found in TESS full-frame images. Zenodo, {zr(25315937)}',
f'Veiga 2026, a vetting census of the Gaia DR4 transit candidates. Zenodo, {zr(25390998)}']
json.dump(E,open('edit.json','w'),ensure_ascii=False,indent=1)
if __name__=='__main__': print(E['relation'][:3000])
