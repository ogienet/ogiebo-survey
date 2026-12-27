"""README and CITATION of the repository for Data Release 7. usage: mkreadme7.py URL_of_paper_VII "December 27, 2026" 2026-12-27"""
import sys,json,re,os; sys.path.insert(0,'/home/claude/p7'); os.chdir('/home/claude/p7')
import facts5 as FA; from facts5 import X,M,T,W,word; import pandas as pd,numpy as np, pass27
URL7,DAY,ISO=sys.argv[1:4]; N=X['N']; ALL=120+N; F0,F1=X['first'],X['last']; solid,weak=95+X['solid'],25+X['weak']; num=lambda n:word(n) if n<=12 else str(n); cap=lambda s:s[0].upper()+s[1:]
wk=sorted(M.NUM[t] for t in M.ORDER if t in W); wtxt=(f'Ogiebo-{wk[0]} to Ogiebo-{wk[-1]}' if len(wk)>2 else ' and '.join(f'Ogiebo-{w}' for w in wk)) if wk else ''; T7=open('doc/title.txt').read().strip()
s=open('/home/claude/night/repo/README.md').read(); assert 'Data Release 7' not in s
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:110]); s=s.replace(a,b)
def sub(p,b):
    global s
    s,n=re.subn(p,lambda m:b,s); assert n==1,(n,p[:90])
c=np.array([M.ODDS[t] for t in M.ORDER]); e1,e2=(1-c[:,0]/100).sum(),(1-c[:,1]/100).sum(); F=pass27.fields(); lc=int(F.light_curves_searched.sum()); S=pd.read_csv('repo7/data_release_7/signals_second_search.csv'); f7=len(F); NQ=pd.read_csv('near7.csv'); NB=len(NQ); NT=int((NQ.fate!='left out').sum())
rep('# The Ogiebo Survey: 120 giant planet candidates around faint TESS stars',f'# The Ogiebo Survey: {ALL} giant planet candidates around faint TESS stars')
rep('This repository goes with four papers on alphaXiv. The first two were posted on December 24, 2026, the third on December 26 and the fourth on December 27:','This repository goes with five papers on alphaXiv. The first two were posted on December 24, 2026, the third on December 26, and the fourth and fifth on December 27:')
m=re.search(r'- \[The Ogiebo Survey VI: [^\n]+',s); s=s[:m.end()]+f'\n- [{T7}]({URL7}). The files match version 1.'+s[m.end():]
rep('For the last six the odds of an error are below one in a hundred each, but such odds have been too low before.',f"For the six after them the odds of an error are below one in a hundred each, but such odds have been too low before. Of the last {num(N)}, {'about '+num(int(round(e1))) if round(e1)>=1 else 'less than one'} is an error by our odds, and about {num(int(round(e2)))} by the cautious ones.")
rep('**For 112 of the 120 we know of no earlier report.**',f'**For {112+N} of the {ALL} we know of no earlier report.**'); rep('For the last six we could not search all of Zenodo.',f'For the last {num(6+N) if 6+N<=12 else 6+N} we could not search all of Zenodo.')
rep('- `light_curves/` has the measured brightness of all 120 candidates',f'- `light_curves/` has the measured brightness of all {ALL} candidates')
rep('- Twenty-five of the 120 are weak (`third_check` says which).',f"- {({26:'Twenty-six',27:'Twenty-seven',28:'Twenty-eight',29:'Twenty-nine',30:'Thirty'}).get(weak,str(weak))} of the {ALL} are weak (`third_check` says which).")
rep('\nLater parts of the survey will be added here as new data releases.',f"""| Data Release 7 | {DAY} | The Ogiebo Survey VII: full tests of {NT} signals that had been just below our bar, the start of a second search of the northern sky in later TESS sectors, and a check of the star radii of all candidates. {cap(num(N))} candidates. `candidates.csv`, `signals_set_aside.csv` and `published_signals.csv` now cover all seven parts. |
| Corrections | {DAY} | Data Release 6: four signals in `signals_without_proof_of_place.csv` that we had called open were on other lists, and the table now says so: TIC 198204688 and 202385191 (Lastovka et al. 2026), TIC 352146955 (dhillonv10 2026 on SkyDex) and TIC 258918831 (a community candidate on ExoFOP). `published_signals.csv` now also names 28 signals that Data Releases 4 and 5 call open and that are on the list of Knowles 2026. `signals_set_aside.csv` has the signals of Survey VII that did not make the list. |

Later parts of the survey will be added here as new data releases.""")
i=s.index('| Data Release 7 |'); assert s[i-1]=='\n'
m=re.search(r'\| The Ogiebo Survey VI \| 6 \|[^\n]+',s); s=s[:m.end()]+f"\n| The Ogiebo Survey VII | 7 | {f7} of later sectors, most of that sky searched before | {lc:,} | Ogiebo-{F0} to Ogiebo-{F1} |"+s[m.end():]
rep('Of the 120 candidates, 95 are solid and 25 are weak (Ogiebo-6, Ogiebo-32 to Ogiebo-38, Ogiebo-54 to Ogiebo-56, Ogiebo-76 to Ogiebo-82, Ogiebo-110 to Ogiebo-115, and Ogiebo-121).',f'Of the {ALL} candidates, {solid} are solid and {weak} are weak (Ogiebo-6, Ogiebo-32 to Ogiebo-38, Ogiebo-54 to Ogiebo-56, Ogiebo-76 to Ogiebo-82, Ogiebo-110 to Ogiebo-115, Ogiebo-121'+(f', and {wtxt}' if wtxt else '')+').')
rep('- `candidates.csv`: all 120 candidates.',f'- `candidates.csv`: all {ALL} candidates.')
ps=pd.read_csv('repo7/published_signals.csv',dtype=str,keep_default_na=False); a,b=len(ps),int((ps.same_star=='yes').sum())
rep('- `published_signals.csv`: 130 signals of our search that others had published before. 118 are on the same star, and 12 came to us from a neighbor of the published star.',f'- `published_signals.csv`: {a} signals of our search that others have published. {b} are on the same star, and {a-b} came to us from a neighbor of the published star. Twenty-eight of them were open signals in Data Releases 4 and 5 when Knowles 2026 listed them as candidates on December 26. The credit for the candidates is his.')
rep('Those of Surveys IV to VI, except TIC 99435196, 147759011, 328815057, 453353493, 468905918 and 470889000 and Ogiebo-63, went through the automatic round only.','Those of Surveys IV to VII, except TIC 99435196, 139115888, 147759011, 328815057, 328999970, 453353493, 468905918 and 470889000 and Ogiebo-63, went through the automatic round only.')
rep('The files that start with `survey_4_`, `survey_5_` and `survey_6_` are the figures of the second, third and fourth papers.','The files that start with `survey_4_`, `survey_5_`, `survey_6_` and `survey_7_` are the figures of the second to the fifth paper.')
rep('\n## Light curves\n',f"""
## Data Release 7

The Ogiebo Survey VII went back to signals that had been just below our bar, and began a second search of the northern sky.

- `candidates_{F0}_{F1}.csv`: the {num(N)} candidates, the same rows as in `candidates.csv`.
- `signals_just_below_the_bar.csv`: the {NB} signals of Data Releases 3 to 6 with first odds of at least 60% and cautious odds of at least 20% that nobody else had reported and that had not had the full tests. The table says what became of each, with the first and the final planet odds.
- `fields_searched_again.csv`: for each of the {f7} fields of the second search the star sample, the number of light curves and the signals. Fields of sectors 48 and 49 were searched with the gentler rule too.
- `signals_second_search.csv`: the {len(S)} stars whose signals passed the automatic round of the second search, or all of it but the proof of their place, with their planet odds from that round and what became of each. "New" means that we know of no earlier report. A note says where the first survey had seen the signal and dropped it. Not every signal has odds. `full_tests` gives the result of the full tests where a star had them, and the final odds follow if it passed.
- `our_candidates_in_the_second_search.csv`: the earlier candidates that lie in these fields, one row for each visit, and whether the second search found the right period.
- `star_check.csv`: the radius of every star from its 2MASS brightness beside the one that we use, the LAMOST values where there are any, and the parallaxes and RUWE values of Gaia DR3 and DR4. For the candidates of Survey VII only the RUWE is given.
- `published_signals_found_again.csv`: signals of the second search that others have published.
- `transit_times.csv`, `single_dips.csv`, `second_check_by_sector.csv` and `third_check_results.csv`: the timing, the single dips, the second check and the third check, as in Data Releases 3 and 5.

## Light curves
""")
rep('`light_curves/` has one table for each of the 120 candidates',f'`light_curves/` has one table for each of the {ALL} candidates')
rep('`survey_4` to Survey IV, `survey_5` to Survey V and `survey_6` to Survey VI.','`survey_4` to Survey IV, `survey_5` to Survey V, `survey_6` to Survey VI and `survey_7` to Survey VII.')
rep('`target_fraction_of_tess_light` for Ogiebo-41 to Ogiebo-121 is',f'`target_fraction_of_tess_light` for Ogiebo-41 to Ogiebo-{F1} is')
rep('`signals_255.csv` and the signal tables of Data Release 6 are those','`signals_255.csv` and the signal tables of Data Release 6 and of the second search in Data Release 7 are those')
rep('[VI](https://www.alphaxiv.org/abs/2612.ogiebo-survey-vi-six-giant-planet-candidates) |',f'[VI](https://www.alphaxiv.org/abs/2612.ogiebo-survey-vi-six-giant-planet-candidates), [VII]({URL7}) |')
open('repo7/README.md','w').write(s); print(len(s),'characters'); print('title',T7)
c=open('/home/claude/night/repo/CITATION.cff').read(); c=re.sub(r'date-released: \S+',f'date-released: {ISO}',c,count=1); T6='The Ogiebo Survey VI: six more giant planet candidates from a second look at the northern sky'; U6='https://www.alphaxiv.org/abs/2612.ogiebo-survey-vi-six-giant-planet-candidates'
b=re.findall(r'(  - type: [\s\S]*?)(?=\n  - type: |\Z)',c); v=[x for x in b if U6 in x]; assert len(v)==1,len(v); n=v[0].replace(T6,T7).replace(U6,URL7); assert T7 in n and URL7 in n; c=c.replace(v[0],v[0].rstrip('\n')+'\n'+n.rstrip('\n')+('\n' if v[0].endswith('\n') else '')); open('repo7/CITATION.cff','w').write(c); print(n)
