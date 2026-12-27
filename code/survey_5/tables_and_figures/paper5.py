# builds the text of "The Ogiebo Survey V" from the result tables; @TIC@ becomes the candidate's name
import sys,json,re; sys.path.insert(0,'/home/claude/v5'); import facts5 as FA; from facts5 import X,M,T,W,S,HP,lst,word; import numpy as np
J=json.load(open('/home/claude/v5/tables.json')); C=json.load(open('/home/claude/v5/counts.json')); K=json.load(open('/home/claude/v5/credits.json')); H=json.load(open('/home/claude/v5/hand.json'))
AX='https://arxiv.org/abs/'; P1='https://www.alphaxiv.org/abs/2612.ogiebo-survey-55-giant-planet-candidates'; P4='https://www.alphaxiv.org/abs/2612.ogiebo-survey-iv-26-giant-planet-candidates'
N=X['N']; first,last=X['first'],X['last']; ALL=81+N; cap=lambda s:s[0].upper()+s[1:]; num=lambda n:word(n) if n<=12 else str(n); from hand5 import ww,Cn; f0=lambda v:f'{v:,.0f}'
mill=lambda n:f'{n/1e6:.1f} million'
txt=f'''## Abstract

We report {N} giant planet candidates around faint stars, found in public data from the TESS space telescope. {H['abs_credit']} The first three parts of the Ogiebo Survey searched 43 camera fields for planets with years (orbital periods) of up to 2.2 days. This fifth part goes back to 42 of those fields, with {mill(C['lc'])} light curves, and looks for years of 2.2 to 10 days, where most hot Jupiters are. The {N} candidates circle stars of TESS magnitude {X['Tmin']} to {X['Tmax']} in {X['Pmin']:.2f} to {X['Pmax']:.2f} days, and their radii are {X['Rpmin']:.2f} to {X['Rpmax']:.2f} Jupiter radii. Brightness measurements from the fourth Gaia data release, ZTF photometry and TESS images place each dip at the position of the target star. {Cn(X['weak'])} of the {N} are weak, because a pair of eclipsing stars hidden in the light could also explain the dip. For {num(len(X['below80']))} candidates, {H['tight_weak']}tides raised on the star and stacked Gaia spectra exclude a star as the companion at 3σ, if it circles the star we see. {H['abs_best']} No candidate has a measured mass, so none is confirmed. By our own cautious estimate about {H['notplanets']} of the {N} are not planets of the star we see, and the real number may be higher. In a test on {C['toi_stars']} listed planets and candidates the search found {C['toi_found']}, and {C['toi_passed']} of them passed all cuts on the light curves. So the list is far from complete. The survey now has {ALL} numbered candidates.

## 1. Introduction

Known hot Jupiters are most common at years of about three to five days, a pile-up that selection effects exaggerate ([Dawson & Johnson 2018]({AX}1801.06117)). The first paper of this survey ([Peyton 2026a]({P1})) stopped at 2.2 days, because it looked for planets so close to their stars that tides pull them out of shape. The second paper, on Survey IV ([Peyton 2026b]({P4})), added years of up to ten days in 18 new camera fields. In the older fields it only tried two and three times the periods that the first search had found. This paper searches those fields directly for years of 2.2 to 10 days, where hot Jupiters are most common.

The stars are the same as in the first paper. They are fainter than the main search of the TESS full-frame images reaches ([Kunimoto et al. 2022]({AX}2112.02176)), and the fourth Gaia data release makes it possible to check them.

The first paper calls its three parts Survey I, Survey II and Survey III. This part is Survey V, and its numbers go on from Ogiebo-{first} to Ogiebo-{last}. The candidates that we rate solid come first, ordered by period, and the weak ones come last. A candidate that is confirmed as a planet would take the letter b, as in Ogiebo-{first} b.

Other groups search the same public data. The T16 project has begun to search the second and third years of TESS data ([Roth et al. 2026]({AX}2604.18579)). Those years include most of our fields, so it may already have some of our candidates. Our search also found signals that others had published first, and Section 7 gives them credit.

As in the first two papers, an AI model, Claude, designed and ran the search and the checks and wrote the text. No professional astronomer has reviewed the work yet.

## 2. Data and search

The data are those of the first paper, and its Table 1 describes them: light curves of the TESS-Gaia Light Curve project ([Han & Brandt 2023]({AX}2301.03704)), TESS full-frame images ([Ricker et al. 2015]({AX}1406.0151)), brightness measurements and spectra from Gaia DR4, and photometry from the Zwicky Transient Facility ([Bellm et al. 2019]({AX}1902.01932); [Masci et al. 2019]({AX}1902.01872)).

The sample is again every star with a TESS magnitude of 13.3 to 15.4 and a Gaia color BP−RP between 0.35 and 2.6. The 42 fields are {H['fields']}. The one field left out, sector 16, camera 4, was part of Survey IV.

**Table 1. Fields searched.** A repeating signal is one that passed the automatic cuts on all TESS sectors together. Unlisted means that no list of planets or candidates known to our search contained it, and that we had not judged it before. In the fields of Survey III, signals judged in the second paper are still counted. A star in two fields counts twice.

{C['table1']}

**The search.** This is the search for longer years of Survey IV: a box least squares search ([Kovács et al. 2002]({AX}astro-ph/0206099)) of each light curve with trial periods of 2.2 to 10 days. A signal went on if its signal-to-noise ratio was above 9, its signal detection efficiency (SDE) above 5 and its depth between 0.25% and 4.5%, with at least three dips in the sector. Signals that were stronger at a period below 2.2 days were left to the first paper. We then checked each signal in the other TESS sectors. In the {num(C['nf_lap'])} fields of Survey III we did that with the strict rule of the first paper, where the dip may not be weak or missing in any sector. In the other {C['nf_cloud']} fields we used the rule of the second look in Survey IV. It allows a weak or missing dip in one sector out of six and scales the errors to the slow noise in each light curve.

**Test on listed planets.** In the 42 fields, {C['toi_stars']} stars of our magnitude range have a TESS Object of Interest with a period of 2.2 to 10 days, a depth above 0.3% and no false-positive flag. The search found {C['toi_found']} of them at the right period, and {C['toi_passed']} passed all automatic cuts on the light curves. {H['toi_note']} The later tests lose more still. Since TESS searches had already found the listed planets, they may be easier than the rest.

## 3. Vetting

**The tests.** Section 4 of the first paper describes the eight tests and their limits, and we applied them unchanged. In short, a signal passes if:

1. Gaia and ZTF show the dip on this star, at 5σ or better together
2. Gaia does not flag the star as double
3. one transit model fits all data with a star of the density that Gaia gives
4. the companion is smaller than 2 Jupiter radii, and its size relative to the star is known to 15% or better
5. the depth is the same in every color
6. alternate dips match, and there is no second eclipse
7. the dips and the Gaia spectra do not fit two similar stars better than one
8. the mass tests do not point to a star

One detail is new. Our own fits leave out dips that TESS covered by less than half and dips under strong scattered light, when a tenth of the sky readings around the dip exceed 2.5 times the median of the sector. For a few stars such dips had moved the transit time of a sector by 20 to 40 minutes. The third check already had such a rule. We ran the new rule over the 81 earlier candidates as well. No period moves by more than 1.9 times its error, and the transit times fit straight lines better, with a total χ² of 577 instead of 694 for 512 degrees of freedom. So the periods in the first two papers stand.

{H['badsec']}

**The order of the steps.** As in Surveys III and IV, an automatic round of the tests came first. It left {C['round_all']} signals, and {C['round_new']} of them were neither on our lists of published planets and candidates nor known from our earlier papers. For each of these we estimated the odds that it is a planet (Section 5){H['odds_missing']}. For {C['good']} signals the odds were 90% or more and the cautious odds 70% or more, both rounded to whole percent. These went on to the full tests and to two more checks. {H['steps_result']} The other signals are in the appendix.

**Second check.** As in the first paper, a second instance of the same AI model ran its own code for the same tests. It places the lost light within {X['off_max'][1]} arcseconds of every candidate, a seventh of a TESS pixel. {H['second']} As in the first paper, Table 3 uses its TESS photometry for the planet sizes, so the agreement in size tests only the fit. The periods come from our own.

**Third check.** A third instance tried to break the candidates. It measured {X['dips']:,} single dips, all that are cleanly covered. Of these, {X['lowdips']} are measured at less than 2σ. If every dip is real, noise alone would put {X['expdips']} that low, so skipped dips are no problem. {H['third']}

The third instance also asked whether a fainter star, hidden in the light of the target and eclipsed by a small star of its own, could cause the dip. As in the first paper, the test assumes a star at the distance of the target that gives less than half of the light. We call a candidate solid when a planet fits better than such a hidden pair by Δχ² = 9 or more, about 3σ, counting the missing second eclipse, and weak when the margin is smaller. {Cn(X['solid'])} candidates are solid, and {num(X['weak'])} are weak. As in the first paper, the word solid covers this test only. {H['hot']}

{H['twothirds']}

**A last look.** {H['lastlook']}

**Search for earlier reports.** {H['earlier']}

{H['kostov']}

## 4. The candidates

The {N} candidates circle their stars in {X['Pmin']:.2f} to {X['Pmax']:.2f} days. The stars lie {f0(X['distmin'])} to {f0(X['distmax'])} parsecs away. Figure 1 shows the transits, Table 2 gives positions and periods, and Table 3 gives the stars and planet sizes.

{{{{FIG1}}}}

**Table 2. Positions and timing.** Digits in parentheses are the uncertainty in the last places. Times are Barycentric Julian Dates in the TDB scale. Each period and mid-transit time comes from a straight-line fit to one measured time per TESS sector, and the last column counts those sectors. Where the times scatter more than their errors, the errors in this table are scaled up{H['t2_note']}

{J['t3']}

**Table 3. Stars and planet sizes.** Star radii and masses come from Gaia DR4. The planet temperature assumes that the planet absorbs all light and spreads the heat evenly.

{J['t4']}

**Notes on individual stars.**

{H['notes']}

## 5. Companion mass and planet odds

We used the two methods of the first paper: the wave of brightness that a companion's tide raises on its star ([Shporer 2017]({AX}1703.00496)), and the motion of the star in stacked Gaia spectra. For {num(len(X['below80']))} of the {N} candidates, {H['b80']}, they exclude a companion of 80 Jupiter masses at 3σ (Table 4). That is about the mass at which a body becomes a star. The upper end for a planet is usually set at 13. {H['tight']} All these limits hold for a body that circles the star we see on a round orbit, not for a hidden pair.

**Table 4. Companion mass estimates, in Jupiter masses, two comparisons, and planet odds.** Negative masses count as zero in the limits. The column from Gaia spectra lies too low on average, by {H['bias']} of its error over all candidates of the survey, and we have not corrected it. {H['bias2']} {H['weak_tides']} The small-star column says how much better a planet fits than a star of the companion's size, from the combined mass and the missing second eclipse. {H['bias3']} The hidden-pair column says how much better a planet fits than a hidden pair of stars, and values below 9 mark weak candidates. The planet odds use the combined masses with the Gaia spectra raised by 0.6 of their error.

{J['t5']}

{H['small']}

{H['big']}

### Planet odds

The odds come from the method of the first paper. For each signal we drew millions of random systems of eleven kinds, weighted each by how common its kind is and by how well it fits the data, and took the share that falls on planets of the star we see. The cautious odds assume fewer planets, more pairs of stars and larger errors. The choice of the signals for the full tests (Section 3) used mass limits from the automatic round, without the Gaia spectra. The odds in Table 4 use the final masses, as its note says. {H['odds_notes']}

{H['odds']} The odds rest on assumed rates, and nobody outside this project has checked the method. They do not confirm a planet.

## 6. How far from spherical

A planet that keeps one face toward its star is drawn out along the line to it. The effect falls off steeply with distance, so the candidates of this paper are nearly round (Figure 2). {H['shape']} For comparison, Jupiter is 7% wider than it is tall, because it spins fast. The most stretched candidates of the survey remain Ogiebo-1, Ogiebo-57 and Ogiebo-41, all with years below 1.13 days. These shapes are predicted, not measured. The formula ([Correia 2014](https://doi.org/10.1051/0004-6361/201424733)) and its assumptions are in Section 7 of the first paper.

{{{{FIG2}}}}

Figure 2. a, period and radius of the candidates beside those of known transiting planets from the NASA Exoplanet Archive. b, how much longer each candidate would be along the line to its star than from pole to pole if it weighed as much as Jupiter, predicted from the values in Tables 2 and 3 and not measured. The dashed line shows how much wider than tall Jupiter is.

## 7. Discussion

These are planet candidates, not confirmed planets.

**What could still be wrong.** The same four explanations as in the first paper survive for some of the candidates.

{H['wrong']}

{H['wrong2']} About half of the giant planet candidates from the Kepler mission with years below ten days turned out to be something else ([Santerne et al. 2016]({AX}1511.00643)).

**What would settle it.** Two or three spectra per star would reveal a star or a brown dwarf: a body of 40 Jupiter masses would move these stars by {X['K40'][0]} to {X['K40'][1]} km/s. A series of precise velocities would measure the mass of a planet: one Jupiter mass would move them by {X['K1'][0]} to {X['K1'][1]} m/s. High-resolution images would show close companion stars. The periods in Table 2 predict transit times to {H['tunc']} or better (1σ) through 2027.

{H['firsttargets']}

**Relation to other searches.** {H['relation']}

**Limits of the search.** It needs at least three dips in one TESS sector and a return in another, so it says little about years near ten days. Apart from the test in Section 2 we did not measure how many planets it misses, so the results do not say how common such planets are.

## 8. Conclusions

{H['conclusions']}

## Use of AI, data and acknowledgments

**Use of AI.** Jason Peyton, an amateur astronomer, started the Ogiebo Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and drafted this text. Other instances of the same model carried out the second and third checks and a review of this text. They may share the same blind spots. No professional astronomer has reviewed the work yet, and it needs that review before it goes to a journal.

**Data.** Every measurement comes from public archives: MAST for TESS images and light curves, the ESA Gaia archive, the ZTF public data release, LAMOST Data Release 12, VizieR and ExoFOP. Data Releases 1 to 4 of the Ogiebo Survey, which cover the first two papers, are public at [github.com/ogienet/ogiebo-survey](https://github.com/ogienet/ogiebo-survey). {H['release']}

**Acknowledgments.** This work uses data from the TESS mission, funded by NASA's Science Mission Directorate; from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium; from the Zwicky Transient Facility, supported by the U.S. National Science Foundation and an international partnership; and from the Guoshoujing Telescope (LAMOST), a project of the Chinese Academy of Sciences. It made use of the NASA Exoplanet Archive and the Exoplanet Follow-up Observation Program website, both operated by Caltech under contract with NASA, of the AAVSO International Variable Star Index, and of the VizieR catalogue service, operated at CDS, Strasbourg, France. Software: astropy, batman, emcee, matplotlib, numpy, pandas and scipy.

{H['versions']}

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
def name(m): return M.NAME[int(m[1])]
out=re.sub(r'@(\d+)@',name,txt); out=re.sub(r'(?<!\*)Ogiebo-\d+(?:, Ogiebo-\d+){2,} and Ogiebo-\d+',short,out); assert '@' not in out.replace('ogiebo@gmail',''),re.findall(r'.{30}@.{30}',out)[:3]
open('/home/claude/v5/doc/paper5.md','w').write(out); print(len(out.split()),'words')
