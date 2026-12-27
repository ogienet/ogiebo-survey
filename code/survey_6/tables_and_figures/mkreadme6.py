"""README and CITATION of the repository for Data Release 6. usage: mkreadme6.py URL_of_paper_VI "December 27, 2026" 2026-12-27"""
import sys,json,re,os; sys.path.insert(0,'/home/claude/p6'); os.chdir('/home/claude/p6')
import facts5 as FA; from facts5 import X,M,T,W,word; import pandas as pd; from nums6 import SL,UN,GAP
URL6,DAY,ISO=sys.argv[1:4]; N=X['N']; ALL=114+N; F0,F1=X['first'],X['last']; solid,weak=90+X['solid'],24+X['weak']; num=lambda n:word(n) if n<=12 else str(n); cap=lambda s:s[0].upper()+s[1:]; G=GAP or {}
wk=[M.NUM[t] for t in M.ORDER if t in W]; wtxt=f'Ogiebo-{wk[0]} to Ogiebo-{wk[-1]}' if len(wk)>2 else ' and '.join(f'Ogiebo-{w}' for w in wk); T6=open('doc/title.txt').read().strip(); T6=T6 if T6.startswith('The') else 'The '+T6
s=open('/home/claude/night/repo/README.md').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:110]); s=s.replace(a,b)
def sub(p,b):
    global s
    s,n=re.subn(p,lambda m:b,s); assert n==1,(n,p[:90])
rep('# The Ogiebo Survey: 114 giant planet candidates around faint TESS stars',f'# The Ogiebo Survey: {ALL} giant planet candidates around faint TESS stars')
rep('This repository goes with three papers on alphaXiv. The first two were posted on December 24, 2026, the third on December 26:',f'This repository goes with four papers on alphaXiv. The first two were posted on December 24, 2026, the third on December 26 and the fourth on {DAY.split(",")[0]}:')
m=re.search(r'- \[The Ogiebo Survey V: [^\n]+',s); s=s[:m.end()]+f'\n- [{T6}]({URL6}). The files match version 1.'+s[m.end():]
rep('and about five of the last 33 are not planets of the star we see',f"and about five of the 33 after them are not planets of the star we see"); s=s.replace('and the real numbers may be higher.',f'and the real numbers may be higher. For the last {num(N)} the odds of an error are below one in a hundred each, but such odds have been too low before.'); s=s.replace('about five of the next 26 about five','about five of the next 26, about five')
rep('**For 106 of the 114 we know of no earlier report.** New records on Zenodo are covered up to the evening of December 26.',f"**For {106+N} of the {ALL} we know of no earlier report.** For the first 114, new records on Zenodo are covered up to the evening of December 26. For the last {num(N)} we could not search all of Zenodo.")
rep('The files match version 9.','The files match version 10.'); rep('The files match version 6.','The files match version 7.'); rep('The files match version 4.','The files match version 5.')
rep('- `light_curves/` has the measured brightness of all 114 candidates',f'- `light_curves/` has the measured brightness of all {ALL} candidates')
sub(r'- Twenty-four of the 114 are weak \(`third_check` says which\)\.',f"- {cap(num(weak)) if weak<=12 else {25:'Twenty-five',26:'Twenty-six',27:'Twenty-seven',28:'Twenty-eight',29:'Twenty-nine'}[weak]} of the {ALL} are weak (`third_check` says which).")
rep('\nLater parts of the survey will be added here as new data releases.',f"""| Corrections | {DAY} | New sizes of Ogiebo-53 (1.40 instead of 1.35 Jupiter radii) and Ogiebo-86 (1.16 instead of 1.20), and the values that follow from them, in `candidates.csv` and `candidates_83_115.csv`. The first fits had taken their dips to be too short. Three figures are redrawn. `signals_255.csv` now has planet odds for TIC 374270928. Some tables of our programs had lost the last digits of Gaia star numbers. We repeated the tests of the 112 signals that this had touched. Four more pass the automatic round, all below our bar for the planet odds: TIC 138895770, 142307937 and 180607750 of Survey IV and TIC 301501218 of Survey V. No candidate changed. |
| Data Release 6 | {DAY} | The Ogiebo Survey VI: a second look at 28 fields with a gentler rule, signals that had lacked the proof of their place, and the last gap in the sky of the first round. {cap(num(N))} candidates. `candidates.csv`, `signals_set_aside.csv` and `published_signals.csv` now cover all six parts. |

Later parts of the survey will be added here as new data releases.""")
i=s.index('| Data Release 6 |'); assert s[i-1]=='\n'
m=re.search(r'\| The Ogiebo Survey V \| 5 \|[^\n]+',s); s=s[:m.end()]+f"\n| The Ogiebo Survey VI | 6 | {G.get('nfields_txt','2, and 28 searched before')} | {G.get('lc',0):,} in the two new fields | Ogiebo-{F0} to Ogiebo-{F1} |"+s[m.end():]
sub(r'Of the 114 candidates, 90 are solid and 24 are weak \((.*?)\)\.',f'Of the {ALL} candidates, {solid} are solid and {weak} are weak (Ogiebo-6, Ogiebo-32 to Ogiebo-38, Ogiebo-54 to Ogiebo-56, Ogiebo-76 to Ogiebo-82, Ogiebo-110 to Ogiebo-115, and {wtxt}).')
rep('- `candidates.csv`: all 114 candidates.',f'- `candidates.csv`: all {ALL} candidates.')
ps=pd.read_csv('repo6/published_signals.csv',dtype=str,keep_default_na=False); a,b=len(ps),int((ps.same_star=='yes').sum())
sub(r'- `published_signals\.csv`: 101 signals of our search that others had published before\. 91 are on the same star, and 10 came to us from a neighbor of the published star\.',f'- `published_signals.csv`: {a} signals of our search that others had published before. {b} are on the same star, and {a-b} came to us from a neighbor of the published star.')
rep('Those of Surveys IV and V, except TIC 99435196, 147759011, 453353493, 468905918 and 470889000 and Ogiebo-63, went through the automatic round only.','Those of Surveys IV to VI, except TIC 99435196, 147759011, 328815057, 453353493, 468905918 and 470889000 and Ogiebo-63, went through the automatic round only.')
rep('The files that start with `survey_4_` and `survey_5_` are the figures of the second and third papers.','The files that start with `survey_4_`, `survey_5_` and `survey_6_` are the figures of the second, third and fourth papers.')
gaptxt=(f"\n- `fields_searched.csv`: for the two new fields the number of light curves, the stars checked and the signals.\n- `signals_last_gap.csv`: the 80 signals of these two fields that passed the automatic round, or all of it but the proof of their place, with their planet odds and what became of each." if G.get('fields') else '')
rep('\n## Light curves\n',f"""
## Data Release 6

The Ogiebo Survey VI finished the first round in the northern sky in three steps.

- `candidates_{F0}_{F1}.csv`: the {num(N)} candidates, the same rows as in `candidates.csv`.
- `signals_second_look.csv`: the {SL['left']} signals that the gentler rule added and that passed the automatic round, with their planet odds and what became of each.
- `signals_without_proof_of_place.csv`: {UN['odds']} signals of all searches so far that passed the automatic round except for the proof that the dip is on the star, and that Gaia and ZTF allow, with their planet odds and what became of each. The sizes in these two tables come from the automatic round.{gaptxt}
- `published_signals_found_again.csv`: signals of this part that others had published first.
- `transit_times.csv`, `single_dips.csv`, `second_check_by_sector.csv` and `third_check_results.csv`: the timing, the single dips, the second check and the third check, as in Data Releases 3 and 5. The period of Ogiebo-117 comes from TESS, Gaia and ZTF together, so it differs from a line through its three rows in `transit_times.csv`.

## Light curves
""")
rep('`light_curves/` has one table for each of the 114 candidates',f'`light_curves/` has one table for each of the {ALL} candidates')
rep('`survey_4` to Survey IV and `survey_5` to Survey V.','`survey_4` to Survey IV, `survey_5` to Survey V and `survey_6` to Survey VI.')
rep('`target_fraction_of_tess_light` for Ogiebo-41 to Ogiebo-115 is',f'`target_fraction_of_tess_light` for Ogiebo-41 to Ogiebo-{F1} is')
rep('Section 6 of the first paper and Section 5 of the other two say what a correction of the masses would change.','Section 6 of the first paper and Section 5 of the others say what a correction of the masses would change.')
rep('the offset over all 114 candidates.','the offset over the first 114 candidates.')
rep('The odds in `signals_52.csv`, `signals_102.csv` and `signals_255.csv` are those','The odds in `signals_52.csv`, `signals_102.csv`, `signals_255.csv` and the signal tables of Data Release 6 are those')
rep('[V](https://www.alphaxiv.org/abs/2612.ogiebo-survey-v-33-giant-planet-candidates) |',f'[V](https://www.alphaxiv.org/abs/2612.ogiebo-survey-v-33-giant-planet-candidates), [VI]({URL6}) |')
rep('The 106 also have three entries on SkyDex','Those of Surveys I to V, 106 in all, also have three entries on SkyDex'); open('repo6/README.md','w').write(s); print(len(s),'characters'); print('title',T6)
c=open('/home/claude/night/repo/CITATION.cff').read(); c=re.sub(r'date-released: \S+',f'date-released: {ISO}',c,count=1); i=c.index('  - type',c.index('Survey V:')-400) if False else None
b=re.findall(r'(  - type: [\s\S]*?)(?=\n  - type: |\Z)',c); v=[x for x in b if 'ogiebo-survey-v-33' in x]; assert len(v)==1,len(v); n=v[0].replace('The Ogiebo Survey V: 33 giant planet candidates with years of two to eight days',T6).replace('https://www.alphaxiv.org/abs/2612.ogiebo-survey-v-33-giant-planet-candidates',URL6); n=re.sub(r'day: \d+',f'day: {int(ISO[-2:])}',n); c=c.replace(v[0],v[0].rstrip('\n')+'\n'+n.rstrip('\n')+('\n' if v[0].endswith('\n') else '')); open('repo6/CITATION.cff','w').write(c); print(n)
