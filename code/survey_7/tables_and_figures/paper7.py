# builds the text of "The Ogiebo Survey VII" from the result tables; @TIC@ becomes the candidate's name
import sys,json,re,os; sys.path.insert(0,'/home/claude/p7'); os.chdir('/home/claude/p7'); import numpy as np,pandas as pd
import facts5 as FA, star5 as ST; from facts5 import X,M,T,W,S,HP,lst,word; from notes5 import season; import nums7
AX='https://arxiv.org/abs/'; Z='https://doi.org/10.5281/zenodo.'; A='https://www.alphaxiv.org/abs/2612.'; P1=A+'ogiebo-survey-55-giant-planet-candidates'; P4=A+'ogiebo-survey-iv-26-giant-planet-candidates'; P5=A+'ogiebo-survey-v-33-giant-planet-candidates'; P6=A+'ogiebo-survey-vi-six-giant-planet-candidates'
cap=lambda s:s[0].upper()+s[1:]; num=lambda n:word(n) if n<=12 else str(n); Cn=lambda n:cap(word(n)) if n<=20 else str(n); MN='−'; tl=lambda L:', '.join(map(str,L[:-1]))+' and '+str(L[-1]) if len(L)>1 else str(L[0]); f0=lambda v:f'{v:,.0f}'
def sg(v,n=0): r=f'{abs(v):.{n}f}'; return (MN if v<0 and float(r)!=0 else '')+r
O=M.ORDER; N=len(O); first,last=X['first'],X['last']; solid=[t for t in O if t not in W]; weak=[t for t in O if t in W]; r=lambda t:T.loc[t]; t5=ST.t5; ALL=last-1
t3,t4,t5m,_=M.tables(HP); D2=ST.D; NR=pd.read_csv('near7.csv',keep_default_na=False,na_values=['']); NR['fail']=NR.fail.fillna(''); from extra7 import EXTRA,SETASIDE
NEARC=[t for t in O if t in set(NR.tic)]; PASS=[t for t in O if t not in NEARC]; import pass27; P2=pass27.build(globals()); SC=nums7.starcheck(); SC.update(nums7.newstars(O))
below=X['below80']; c=np.array([M.ODDS[t] for t in O]); L_=lambda t:float(ST.LU[t][1]); ev=[t for t in O if t in ST.LU and L_(t)>=.9]
import hand7 as H7; H=H7.build(globals())
txt=f'''## Abstract

{H['abstract']}

## 1. Introduction

The Ogiebo Survey looks for giant planets around faint stars in public data from the TESS space telescope. Six parts in four papers ([Peyton 2026a]({P1}), [2026b]({P4}), [2026c]({P5}) and [2026d]({P6})) have listed 120 candidates. They searched 62 camera fields for planets with years (orbital periods) of 0.45 to 10 days. This seventh part goes back to signals that we had put aside because their planet odds were just below our bar, and gives them the full tests. It also starts a second search of the northern sky, in later TESS sectors and with fainter stars. And it checks the star radii on which all planet sizes of the survey rest.

The numbers go on from Ogiebo-{first} to Ogiebo-{last}. {H['order']} A candidate that is confirmed as a planet would take the letter b, as in Ogiebo-{first} b.

As in the earlier papers, an AI model, Claude, designed and ran the search and the checks and wrote the text. No professional astronomer has reviewed the work yet.

## 2. Where the candidates come from

The data are those of the first paper: light curves of the TESS-Gaia Light Curve project ([Han & Brandt 2023]({AX}2301.03704)), TESS full-frame images ([Ricker et al. 2015]({AX}1406.0151)), brightness measurements and spectra from Gaia DR4, and photometry from the Zwicky Transient Facility ([Bellm et al. 2019]({AX}1902.01932); [Masci et al. 2019]({AX}1902.01872)).

**Table 1. Where the candidates come from.** {H.get('t1_note','')}

{H['table1']}

**Signals just below the bar.** {H['near']}

**What the first odds were worth.** {H['calib']}

**A second search of the north.** {H['second']}

**A stricter rule for close double stars.** {H['ruwe']}

{H['map']}

{{{{FIG1}}}}

## 3. Vetting

**The tests.** Section 4 of the first paper describes the eight tests and their limits. In short, a signal passes if:

1. Gaia and ZTF show the dip on this star, at 5σ or better together
2. Gaia does not flag the star as double
3. one transit model fits all data with a star of the density that Gaia gives
4. the companion is smaller than 2 Jupiter radii, and its size relative to the star is known to 15% or better
5. the depth is the same in every color
6. alternate dips match, and there is no second eclipse
7. the dips and the Gaia spectra do not fit two similar stars better than one
8. the mass tests do not point to a star

{H['test1']}

**Second check.** A second instance of the same AI model ran its own code for the same tests. It places the lost light within {X['off_max'][1]} arcseconds of every candidate, {H['pixelpart']}. {H['second_check']}

**Third check.** A third instance tried to break the candidates. It measured {X['dips']:,} single dips, all that are cleanly covered. Of these, {X['lowdips']} are measured at less than 2σ, and noise alone would put {X['expdips']} that low if every dip is real. So no period is half or a third of the true one. {H['third']}

The third instance also asked whether a fainter star, hidden in the light of the target and eclipsed by a small star of its own, could cause the dip. We call a candidate solid when a planet fits better than such a hidden pair by Δχ² = 9 or more, about 3σ, and weak when the margin is smaller. {H['solid']}

**Search for earlier reports.** {H['earlier']}

## 4. The candidates

The {num(N)} candidates circle their stars in {X['Pmin']:.2f} to {X['Pmax']:.2f} days. The stars lie {f0(X['distmin'])} to {f0(X['distmax'])} parsecs away. Figure 2 shows the transits, Table 2 gives positions and periods, and Table 3 gives the stars and planet sizes.

{{{{FIG2}}}}

**Table 2. Positions and timing.** Digits in parentheses are the uncertainty in the last places. Times are Barycentric Julian Dates in the TDB scale. Each period and mid-transit time comes from a straight-line fit to one measured time per TESS sector, and the last column counts those sectors. {H['t2_note']}

{t3}

**Table 3. Stars and planet sizes.** Star radii and masses come from Gaia DR4. The planet temperature assumes that the planet absorbs all light and spreads the heat evenly.

{t4}

**Notes on individual stars.**

{H['notes']}

{H['small_stars']}

## 5. Companion mass and planet odds

We used the two methods of the first paper: the wave of brightness that a companion's tide raises on its star ([Shporer 2017]({AX}1703.00496)), and the motion of the star in stacked Gaia spectra. {H['mass']} All these limits hold for a body that circles the star we see on a round orbit, not for a hidden pair.

{H['wrongsign']}

**Table 4. Companion mass estimates, in Jupiter masses, two comparisons, and planet odds.** Negative masses count as zero in the limits. The column from Gaia spectra lies too low on average, by {H['bias']} of its error over all candidates of the survey, and we have not corrected it. {H['bias2']} The small-star column says how much better a planet fits than a star of the companion's size, from the combined mass and the missing second eclipse. The hidden-pair column says how much better a planet fits than a hidden pair of stars, and values below 9 mark weak candidates. The planet odds use the combined masses with the Gaia spectra raised by 0.6 of their error.

{t5m}

{H['small']}

{H['big']}

**Planet odds.** The odds come from the method of the first paper. For each signal we drew millions of random systems of eleven kinds, weighted each by how common its kind is and by how well it fits the data, and took the share that falls on planets of the star we see. The cautious odds assume fewer planets, more pairs of stars and larger errors. {H['odds']} The odds rest on assumed rates, and nobody outside this project has checked the method. They do not confirm a planet.

## 6. A check of the stars

{H['stars']}

## 7. Discussion

These are planet candidates, not confirmed planets.

**What could still be wrong.** {H['wrong']}

**Shape.** {H['shape']}

**What would settle it.** Two or three spectra per star would reveal a star or a brown dwarf: a body of 40 Jupiter masses would move these stars by {X['K40'][0]} to {X['K40'][1]} km/s. A series of precise velocities would measure the mass of a planet: one Jupiter mass would move them by {X['K1'][0]} to {X['K1'][1]} m/s. The periods in Table 2 predict transit times to {int(np.ceil(T.tunc27.max()))} minutes or better (1σ) through 2027. {H['firsttargets']}

**Relation to other searches.** {H['relation']}

**Limits.** {H['limits']}

## 8. Conclusions

{H['conclusions']}

## Use of AI, data and acknowledgments

**Use of AI.** Jason Peyton, an amateur astronomer, started the Ogiebo Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and drafted this text. Other instances of the same model carried out the second and third checks. They may share the same blind spots. No professional astronomer has reviewed the work yet, and it needs that review before it goes to a journal.

**Data.** Every measurement comes from public archives: MAST for TESS images and light curves, the ESA Gaia archive, the ZTF public data release, VizieR and ExoFOP. {H['release']}

**Acknowledgments.** This work uses data from the TESS mission, funded by NASA's Science Mission Directorate; from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium; and from the Zwicky Transient Facility, supported by the U.S. National Science Foundation and an international partnership. It uses data products from the Two Micron All Sky Survey, a joint project of the University of Massachusetts and the Infrared Processing and Analysis Center at Caltech, funded by NASA and the National Science Foundation, and from the LAMOST telescope of the Chinese Academy of Sciences. It made use of the NASA Exoplanet Archive and the Exoplanet Follow-up Observation Program website, both operated by Caltech under contract with NASA, of the AAVSO International Variable Star Index, and of the VizieR catalogue service, operated at CDS, Strasbourg, France. Software: astropy, batman, emcee, matplotlib, numpy, pandas and scipy.

## Appendix: signals set aside

{H['appendix']}

## References

{H['refs']}
'''
def short(m):
    n=[int(x) for x in re.findall(r'\d+',m[0])]; L=[]; i=0
    while i<len(n):
        j=i
        while j+1<len(n) and n[j+1]==n[j]+1: j+=1
        if j-i>=2: L.append(f'{n[i]} to {n[j]}'); i=j+1
        else: L.append(str(n[i])); i+=1
    return 'Ogiebo-'+(L[0] if len(L)==1 else ', '.join(L[:-1])+' and '+L[-1])
out=re.sub(r'@(\d+)@',lambda m:M.NAME[int(m[1])],txt); out=re.sub(r'(?<!\*)Ogiebo-\d+(?:, Ogiebo-\d+){2,} and Ogiebo-\d+',short,out); assert '@' not in out.replace('ogiebo@gmail',''),re.findall(r'.{30}@.{30}',out)[:3]
out=re.sub(r'\n{3,}','\n\n',out)
def nw(n):
    a='zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen eighteen nineteen'.split(); t='x x twenty thirty forty fifty sixty seventy eighty ninety'.split(); w=a[n] if n<20 else t[n//10]+('-'+a[n%10] if n%10 else ''); return w[0].upper()+w[1:]
q=out.index('## References'); out=re.sub(r'((?<=[.!?] )|(?<=\*\* )|(?<=\n\n))(\d{2})(?= [a-z])',lambda m:nw(int(m[2])),out[:q])+out[q:]
assert 'TODO' not in out or '--draft' in sys.argv,[l[:120] for l in out.split('\n') if 'TODO' in l]
os.makedirs('/home/claude/p7/doc',exist_ok=True); open('/home/claude/p7/doc/paper7.md','w').write(out); print(len(out.split()),'words'); print([l[:160] for l in out.split('\n') if 'TODO' in l])
