"""README of the repository for Data Release 5. usage: mkreadme5.py URL_of_paper_V DATE_TEXT"""
import sys,json,re; sys.path.insert(0,'/home/claude/v5'); import os; os.chdir('/home/claude/v5')
import facts5 as FA; from facts5 import X,M,T,W,word; import counts5 as C5, pandas as pd; from hand5 import Cn
URL5=sys.argv[1]; DAY=sys.argv[2]; N=X['N']; ALL=81+N; F0,F1=X['first'],X['last']; solid,weak=63+X['solid'],18+X['weak']; num=lambda n:word(n) if n<=12 else str(n); cap=lambda s:s[0].upper()+s[1:]
wk=[M.NUM[t] for t in M.ORDER if t in W]; wtxt=f'Ogiebo-{wk[0]} to Ogiebo-{wk[-1]}' if len(wk)>2 else ' and '.join(f'Ogiebo-{w}' for w in wk); T5=f"The Ogiebo Survey V: {N} giant planet candidates with years of two to {num(int(-(-X['Pmax']//1)))} days"
H=json.load(open('hand.json')); s=open('/home/claude/night/repo/README.md').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:110]); s=s.replace(a,b)
rep('# The Ogiebo Survey: 81 giant planet candidates around faint TESS stars',f'# The Ogiebo Survey: {ALL} giant planet candidates around faint TESS stars')
rep('This repository goes with two papers on alphaXiv, both first posted on December 24, 2026:','This repository goes with three papers on alphaXiv. The first two were posted on December 24, 2026, the third on December 26:')
rep('The files match version 6.','The files match version 7.')
rep('The files match version 4.',f'The files match version 5.\n- [{T5}]({URL5}). The files match version 1.')
rep('By our own estimates about 7 to 15 of the first 55 and about four of the other 26 are not planets of the star we see',f"By our own estimates about 7 to 15 of the first 55, about four of the next 26 and about {H['notplanets']} of the last {N} are not planets of the star we see")
rep('**For 73 of the 81 we know of no earlier report.**',f'**For {73+N} of the {ALL} we know of no earlier report.**')
rep('The 73 also have two entries on SkyDex, one for [Surveys I to III](https://skydex.org/ogiebo-survey-giant-planets) and one for [Survey IV](https://skydex.org/ogiebo-survey-iv-giant-planets).','The 73 of Surveys I to IV also have two entries on SkyDex, one for [Surveys I to III](https://skydex.org/ogiebo-survey-giant-planets) and one for [Survey IV](https://skydex.org/ogiebo-survey-iv-giant-planets).')
rep('- `light_curves/` has the measured brightness of all 81 candidates',f'- `light_curves/` has the measured brightness of all {ALL} candidates')
rep('- Eighteen of the 81 are weak (`third_check` says which).',f'- {Cn(weak)} of the {ALL} are weak (`third_check` says which).')
rep('\nLater parts of the survey will be added here as new data releases.',f"""| Data Release 5 | {DAY} | The Ogiebo Survey V: 42 of the fields of Surveys I to III searched again for years of 2.2 to 10 days, {C5.A['searched']/1e6:.1f} million light curves, {N} candidates. `candidates.csv`, `signals_set_aside.csv` and `published_signals.csv` now cover all five parts. |
| Corrections | {DAY} | Data Release 1: one infinite depth in `second_check_by_sector.csv` (TIC 308025598, sector 24) and its error are now empty. Data Release 4: sector 79 of Ogiebo-60 is now marked as not used in the size fit, because the light of the star scatters by 11% there, so `sectors_in_size_fit` is 37 instead of 38 and its light curve no longer has a `depth_scale` in that sector. In `second_check_by_sector.csv` two infinite depths and their errors are now empty. No size, period or test result has changed. |

Later parts of the survey will be added here as new data releases.""")
i=s.index('| Data Release 5 |'); assert s[i-1]=='\n'
rep('| The Ogiebo Survey IV | 4 | 18 | 8,604,331 | Ogiebo-57 to Ogiebo-82 |',f"| The Ogiebo Survey IV | 4 | 18 | 8,604,331 | Ogiebo-57 to Ogiebo-82 |\n| The Ogiebo Survey V | 5 | 42, all searched before | {C5.A['searched']/1e6:.1f} million, searched before | Ogiebo-{F0} to Ogiebo-{F1} |")
rep('Of the 81 candidates, 63 are solid and 18 are weak (Ogiebo-6, Ogiebo-32 to Ogiebo-38, Ogiebo-54 to Ogiebo-56 and Ogiebo-76 to Ogiebo-82).',f'Of the {ALL} candidates, {solid} are solid and {weak} are weak (Ogiebo-6, Ogiebo-32 to Ogiebo-38, Ogiebo-54 to Ogiebo-56, Ogiebo-76 to Ogiebo-82, and {wtxt}).')
rep('- `candidates.csv`: all 81 candidates.',f'- `candidates.csv`: all {ALL} candidates.')
ps=pd.read_csv('repo5/published_signals.csv',dtype=str,keep_default_na=False); a,b=len(ps),int((ps.same_star=='yes').sum())
rep('- `published_signals.csv`: 81 signals of our search that others had published before. 72 are on the same star, and 9 came to us from a neighbor of the published star. `passed_our_tests` says whether the signal passed our tests. Those of Survey IV, except TIC 453353493 and Ogiebo-63, went through the automatic round only.',f'- `published_signals.csv`: {a} signals of our search that others had published before. {b} are on the same star, and {a-b} came to us from a neighbor of the published star. `passed_our_tests` says whether the signal passed our tests. Those of Surveys IV and V, except TIC 99435196, 147759011, 453353493, 468905918 and 470889000 and Ogiebo-63, went through the automatic round only.')
rep('The files that start with `survey_4_` are the figures of the second paper.','The files that start with `survey_4_` and `survey_5_` are the figures of the second and third papers.')
import os; sig=[f for f in os.listdir('repo5/data_release_5') if f.startswith('signals_')][0]; ns=int(re.search(r'\d+',sig)[0]); pa=len(pd.read_csv('repo5/data_release_5/published_signals_found_again.csv'))
rep('\n## Light curves\n',f"""
## Data Release 5

The Ogiebo Survey V went back to 42 of the 43 fields of Surveys I to III and searched them for years of 2.2 to 10 days.

- `candidates_{F0}_{F1}.csv`: the {N} candidates, the same rows as in `candidates.csv`.
- `fields_searched.csv`: for each of the 42 fields the number of light curves, the stars checked and the signals. "Already listed" are signals on lists of known planets and candidates, "judged before" those that an earlier part of the survey had settled.
- `{sig}`: the {ns} signals that passed the automatic round, with their planet odds and what became of each. The sizes in it come from that round, before the final fits.
- `published_signals_found_again.csv`: {pa} of them that others had published first.
- `transit_times.csv`, `single_dips.csv`, `second_check_by_sector.csv` and `third_check_results.csv`: the timing, the single dips, the second check and the third check, as in Data Release 3. New in this release: our own fits leave out dips that TESS covered by less than half and dips under strong scattered light.
- `retimed_periods_1_82.csv` and `retimed_transit_times_1_82.csv`: the periods and transit times of the 81 earlier candidates, measured again with this new rule. No period differs from the published one by more than 1.9 times its error, so `candidates.csv` keeps the published periods.

## Light curves
""")
rep('`light_curves/` has one table for each of the 81 candidates',f'`light_curves/` has one table for each of the {ALL} candidates')
rep('| `depth_scale` | multiply the depth of a TESS dip by this to get the depth on the star itself |','| `depth_scale` | multiply the depth of a TESS dip by this to get the depth on the star itself; empty where the sector has no good measurement |')
rep('`survey_3` to Survey III and `survey_4` to Survey IV. The planet odds of Survey IV come from the programs','`survey_3` to Survey III, `survey_4` to Survey IV and `survey_5` to Survey V. The folder of each part holds the programs that were new or had changed. The planet odds of Surveys IV and V come from the programs')
rep('`target_fraction_of_tess_light` for Ogiebo-41 to Ogiebo-82 is',f'`target_fraction_of_tess_light` for Ogiebo-41 to Ogiebo-{F1} is')
rep('Section 6 of the first paper and Section 5 of the second say what a correction would change.','Section 6 of the first paper and Section 5 of the other two say what a correction would change.')
rep('## The three surveys\n\nJason Peyton\'s three sky surveys are published in the same places: papers on alphaXiv, data [here on GitHub](https://github.com/ogienet), and every find on a wall of [ogiebo.net](https://ogiebo.net).','## The other surveys\n\nJason Peyton\'s sky surveys are published in the same places: papers on alphaXiv, data [here on GitHub](https://github.com/ogienet), and every find on a wall of [ogiebo.net](https://ogiebo.net).')
rep('[IV](https://www.alphaxiv.org/abs/2612.ogiebo-survey-iv-26-giant-planet-candidates) |',f'[IV](https://www.alphaxiv.org/abs/2612.ogiebo-survey-iv-26-giant-planet-candidates), [V]({URL5}) |')
i=s.index('| Peyton Survey |'); j=s.index('\n',i); s=s[:j]+'\n| Maxwell Survey | Small, rocky planets. It goes on where the Marion Survey ends | [maxwell-survey](https://github.com/ogienet/maxwell-survey) | [I](https://www.alphaxiv.org/abs/2612.maxwell-survey-i-small-planets-kepler-orange-dwarfs) |\n| Clofine Survey | Things close to home, such as lost asteroids and comets near the Sun | in preparation | in preparation |'+s[j:]
rep(', AAVSO VSX, SIMBAD.',', AAVSO VSX, VizieR.')
open('repo5/README.md','w').write(s); print(len(s),'characters'); print('title',T5)
