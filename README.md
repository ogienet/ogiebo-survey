# The Ogiebo Survey: 150 giant planet candidates around faint TESS stars

This repository goes with five papers on alphaXiv. The first two were posted on December 24, 2026, the third on December 26, and the fourth and fifth on December 27:

- [The Ogiebo Survey: 55 giant planet candidates around faint TESS stars](https://www.alphaxiv.org/abs/2612.ogiebo-survey-55-giant-planet-candidates), on Surveys I, II and III (years of up to 2.2 days). The files have the correction of December 28, 2026. It is not in version 11 yet and comes with version 12.
- [The Ogiebo Survey IV: 26 giant planet candidates with years of one to seven days](https://www.alphaxiv.org/abs/2612.ogiebo-survey-iv-26-giant-planet-candidates). The files have the correction of December 28, 2026. It is not in version 7 yet and comes with version 8.
- [The Ogiebo Survey V: 33 giant planet candidates with years of two to eight days](https://www.alphaxiv.org/abs/2612.ogiebo-survey-v-33-giant-planet-candidates). The files have the correction of December 28, 2026. It is not in version 5 yet and comes with version 6.
- [The Ogiebo Survey VI: six more giant planet candidates from a second look at the northern sky](https://www.alphaxiv.org/abs/2612.ogiebo-survey-vi-six-giant-planet-candidates). The files have the correction of December 28, 2026. It is not in version 3 yet and comes with version 4.
- [The Ogiebo Survey VII: 30 giant planet candidates from signals just below the bar and a second search](https://www.alphaxiv.org/abs/2612.ogiebo-survey-vii-30-giant-planet-candidates). The files have the correction of December 28, 2026. It is not in version 1 yet and comes with version 2.

**These are candidates, not confirmed planets.** No candidate has a measured mass, and no professional astronomer has reviewed the work yet. By our own estimates about 9 to 17 of the first 55, about five of the next 26 and about five of the 33 after them are not planets of the star we see, and the real numbers may be higher. For the six after them the odds of an error are below one in a hundred each, but such odds have been too low before. Of the last 30, about one is an error by our odds, and about four by the cautious ones.

**For 141 of the 150 we know of no earlier report.** For the first 114, new records on Zenodo are covered up to the evening of December 26. For the last 36 we could not search all of Zenodo. Others reported the other nine first, and we found them on our own: Ogiebo-11, 15, 25, 45 and 51 by dhillonv10 on [SkyDex](https://skydex.org) (December 18 to 24, 2026), Ogiebo-22 and 47 by jonathanbreitg in a [LessWrong post](https://www.lesswrong.com/posts/kdybMpcFJ5iwCDJsd/how-i-discovered-an-exoplanet-and-the-science-apocalypse) (October 20, 2026), Ogiebo-63 by Didh on the [Planet Hunters TESS forum](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2110/4203179?comment=6862492) (December 14, 2026), and Ogiebo-117 by Erwan Tous on [Zenodo](https://doi.org/10.5281/zenodo.25680695) (December 27, 2026, about an hour before our sixth paper). The `new` and `first_reported_by` columns in `candidates.csv` show them. Those of Surveys I to V, 106 in all, also have three entries on SkyDex, one for [Surveys I to III](https://skydex.org/ogiebo-survey-giant-planets), one for [Survey IV](https://skydex.org/ogiebo-survey-iv-giant-planets) and one for [Survey V](https://skydex.org/ogiebo-survey-v-giant-planets).

**One list came out after ours.** On December 26, a few hours after our fifth survey, Peter Knowles posted [318 planet candidates](https://doi.org/10.5281/zenodo.25672450), found in light curves of the same project, also with the help of Claude. Fifteen of them are ours too: Ogiebo-83, 86, 88, 90, 92, 97, 99, 100, 102, 105, 106, 108, 112, 113 and 114. That is a second look at the same data, and no proof that these are planets.

**Who did what.** Jason Peyton, an amateur astronomer, started the Ogiebo Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and wrote the texts. If you find a mistake, please write to Jason Peyton, ogiebo@gmail.com (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)).

## Start here

- `candidates.csv` has one row per star, with position, period, transit time, sizes, test results and planet odds.
- `light_curves/` has the measured brightness of all 150 candidates from TESS, Gaia DR4 and ZTF, one file per star.
- 32 of the 150 are weak (`third_check` says which). For those, a pair of eclipsing stars hidden in the light could also explain the dip.

## Releases

| Release | Date | What it holds |
| --- | --- | --- |
| Data Releases 1, 2 and 3 | December 24, 2026 | The Ogiebo Survey I, II and III: 43 camera fields, 20,950,821 light curves, 55 candidates |
| Addition to Data Release 3 | December 24, 2026 | The star lists of the other seven northern fields, and the code for the planet odds |
| Data Release 4, tables | December 24, 2026 | The Ogiebo Survey IV: 18 more camera fields, 8,604,331 light curves, and a second look at the earlier fields, 26 candidates. `candidates.csv`, `signals_set_aside.csv` and `published_signals.csv` now cover all four parts. |
| Corrections | December 24, 2026 | Wording only: signals are now called grazing where the planet never stands fully in front of the star. No number has changed. |
| Data Release 4, complete | December 25, 2026 | The 26 light curves, the figures and the code of Survey IV. |
| Corrections | December 25, 2026 | Ogiebo-63 was reported first by Didh, so 73 instead of 74 candidates have no earlier report. Binnenfeld et al. 2026 are now named as the authors of the list of transit candidates from Gaia DR4. Odds above 99.9% are written as 99.9. No measurement has changed. |
| Data Release 5 | December 26, 2026 | The Ogiebo Survey V: 42 of the fields of Surveys I to III searched again for years of 2.2 to 10 days, 20.8 million light curves, 33 candidates. `candidates.csv`, `signals_set_aside.csv` and `published_signals.csv` now cover all five parts. |
| Corrections | December 26, 2026 | Data Release 1: one infinite depth in `second_check_by_sector.csv` (TIC 308025598, sector 24) and its error are now empty. Data Release 4: sector 79 of Ogiebo-60 is now marked as not used in the size fit, because the light of the star scatters by 11% there, so `sectors_in_size_fit` is 37 instead of 38 and its light curve no longer has a `depth_scale` in that sector. In `second_check_by_sector.csv` two infinite depths and their errors are now empty. No size, period or test result has changed. |
| Corrections | December 26, 2026 | Data Release 5: new sizes of Ogiebo-90 (1.20 instead of 1.13 Jupiter radii) and Ogiebo-113 (1.13 instead of 1.17), and the values that follow from them. The fit of each had used one bad TESS sector, 84 and 47. `second_check_by_sector.csv` now marks them as not used, and `depth_scale` is empty there. `published_signals.csv` now names Binnenfeld et al. 2026 for TIC 408325268 and says that Crockett lists the signal of TIC 468784322 under the number of a neighbor. `signals_set_aside.csv` has three more published signals. |
| Corrections | December 26, 2026 | New planet odds for all 114 candidates, in `candidates.csv`, `candidates_57_82.csv` and `candidates_83_115.csv`. They now use the final masses, corrected for the offset of the Gaia spectra. Before, they had used rougher masses from an earlier step. Most of them are lower than before. Data Release 4: a new size of Ogiebo-79 (1.38 instead of 1.32 Jupiter radii), and the values that follow from it. Its fit had used one bad TESS sector, 17. `second_check_by_sector.csv` now marks it as not used, `depth_scale` is empty there, and two figures are redrawn. No candidate was added or dropped. |
| Corrections | December 27, 2026 | New sizes of Ogiebo-53 (1.40 instead of 1.35 Jupiter radii) and Ogiebo-86 (1.16 instead of 1.20), and the values that follow from them, in `candidates.csv` and `candidates_83_115.csv`. The first fits had taken their dips to be too short. Three figures are redrawn. `signals_255.csv` now has planet odds for TIC 374270928. Some tables of our programs had lost the last digits of Gaia star numbers. We repeated the tests of the 112 signals that this had touched. Four more pass the automatic round, all below our bar for the planet odds: TIC 138895770, 142307937 and 180607750 of Survey IV and TIC 301501218 of Survey V. No candidate changed. |
| Data Release 6 | December 27, 2026 | The Ogiebo Survey VI: a second look at 28 fields with a gentler rule, signals that had lacked the proof of their place, and the last gap in the sky of the first round. Six candidates. `candidates.csv`, `signals_set_aside.csv` and `published_signals.csv` now cover all six parts. |
| Corrections | December 27, 2026 | Data Release 6: eleven more signals without proof of their place are on stars of the list of Knowles 2026. `published_signals.csv` and `published_signals_found_again.csv` now have them. `signals_without_proof_of_place.csv` now has two signals that we had left out by mistake, TIC 9058809 (planet odds of 0%) and TIC 171853490 (no odds). Its column of sizes has a new name, `odds_fit_radius_rjup`, because the sizes come from the fit of the odds program. `signals_second_look.csv` now calls TIC 353778520 by our own number, Ogiebo-90. The notes below now say which candidates have no RUWE in Gaia DR4. No candidate changed. |
| Data Release 7 | December 27, 2026 | The Ogiebo Survey VII: full tests of 126 signals that had been just below our bar, the start of a second search of the northern sky in later TESS sectors, and a check of the star radii of all candidates. 30 candidates. `candidates.csv`, `signals_set_aside.csv` and `published_signals.csv` now cover all seven parts. |
| Corrections | December 27, 2026 | Data Release 6: four signals in `signals_without_proof_of_place.csv` that we had called open were on other lists, and the table now says so: TIC 198204688 and 202385191 (Lastovka et al. 2026), TIC 352146955 (dhillonv10 2026 on SkyDex) and TIC 258918831 (a community candidate on ExoFOP). `published_signals.csv` now also names 28 signals that Data Releases 4 and 5 call open and that are on the list of Knowles 2026. `signals_set_aside.csv` has the signals of Survey VII that did not make the list. Ogiebo-117 is on a list that Erwan Tous posted on Zenodo about an hour before our sixth paper, and `candidates.csv`, `candidates_116_121.csv` and `published_signals.csv` now give him the credit. |
| Data Release 8, first part | December 27, 2026 | The first signals of the next paper: 36 signals that have had the full tests since the seventh paper. Two of them are at our bar. |
| Corrections | December 27, 2026 | `published_signals.csv` now also names 21 more signals that Data Releases 4 and 5 call open and that are on the list of Knowles 2026, TIC 155852752 among them. |
| Corrections | December 28, 2026 | Avi Agola (@Phytonking), working with Claude, found an error in our code and reported it [on SkyDex](https://skydex.org/ogiebo-survey-giant-planets) on December 28, 2026 (UTC). `rvbatch.py` read every velocity swing from the Gaia spectra 1.5 km/s too low, half a step of its grid. All 149 companion masses from the spectra were 7 to 18 Jupiter masses too low. They are corrected in `candidates.csv` and in the candidate tables of Data Releases 4 to 7, with the combined masses, the 3σ limits and `planet_vs_small_star_sigma`. 52 limits rise by 1 Jupiter mass or more, at most by 13. Ogiebo-32 no longer has a limit below 80. For Ogiebo-4 and Ogiebo-31 a very small star now fits better than a planet in that column too. The same error in `rvk2.py`, `rvone.py`, `rvtest.py` and the third check's `rv.py` is repaired. We worked out the planet odds of all 150 candidates again with the corrected masses. Most change by less than 1 point. Ogiebo-51, 66, 72 and 145 fall just below our bar of 90% and 70%. They stay in the table as candidates, with their new odds. The odds of signals that are not candidates still use the old masses. The odds of Ogiebo-41 come from `odds_all_sectors.py`, as before, because the usual program would keep only one of its TESS sectors. No candidate was added or dropped. |

Later parts of the survey will be added here as new data releases. Published files are not changed without a note in this table.

## The parts of the survey

| Part | Data release | Camera fields | Light curves | Candidates |
| --- | --- | --- | --- | --- |
| The Ogiebo Survey I | 1 | 30 | 7,631,406 | Ogiebo-1 to Ogiebo-38 |
| The Ogiebo Survey II | 2 | 2 | 783,327 | Ogiebo-39 and Ogiebo-40 |
| The Ogiebo Survey III | 3 | 11 | 12,536,088 | Ogiebo-41 to Ogiebo-56 |
| The Ogiebo Survey IV | 4 | 18 | 8,604,331 | Ogiebo-57 to Ogiebo-82 |
| The Ogiebo Survey V | 5 | 42, all searched before | 20.8 million, searched before | Ogiebo-83 to Ogiebo-115 |
| The Ogiebo Survey VI | 6 | 2, and 28 searched before | 1,753,773 in the two new fields | Ogiebo-116 to Ogiebo-121 |
| The Ogiebo Survey VII | 7 | 19 of later sectors, most of that sky searched before | 5,968,224 | Ogiebo-122 to Ogiebo-151 |

The numbers go on from one part to the next. The number 10 is not used, because Nick Benoit had already reported that signal (TIC 406537067, doi:10.5281/zenodo.24406341). A confirmed planet would take the letter b, as in Ogiebo-1 b.

Of the 150 candidates, 118 are solid and 32 are weak (Ogiebo-6, Ogiebo-32 to Ogiebo-38, Ogiebo-54 to Ogiebo-56, Ogiebo-76 to Ogiebo-82, Ogiebo-110 to Ogiebo-115, Ogiebo-121, and Ogiebo-145 to Ogiebo-151). For a weak one, a pair of eclipsing stars hidden in the light could also explain the dip. The column `third_check` says which is which.

## Files for the whole survey

- `candidates.csv`: all 150 candidates. One row per star, with position, period, transit time, sizes, star values, mass limits, test results and planet odds. `data_release` says which part of the survey found it. `new` is "yes" where we know of no earlier report and "no" for the nine that others reported first, and the `first_reported_by`, `first_reported_on` and `first_reported_at` columns say who, when and where.
- `signals_set_aside.csv`: open, published and rejected signals from the appendices of the papers.
- `published_signals.csv`: 215 signals of our search that others have published. 203 are on the same star, and 12 came to us from a neighbor of the published star. Fifty-two of them were open signals in Data Releases 4 and 5 when Knowles 2026 listed them as candidates on December 26. The credit for the candidates is his. `passed_our_tests` says whether the signal passed our tests. Those of Surveys IV to VII, except TIC 26521967, 99435196, 139115888, 147759011, 328815057, 328999970, 440768655, 453353493, 468905918 and 470889000, Ogiebo-63 and Ogiebo-117, went through the automatic round only. The list is not complete.
- `figures/`: the figures of the first paper. `figure1_transits_a.png` shows Ogiebo-1 to 20, `figure1_transits_b.png` 21 to 40 and `figure1_transits_c.png` 41 to 56. `figure2_ogiebo2_velocities.png` shows the velocities of Ogiebo-2. The files that start with `survey_4_`, `survey_5_`, `survey_6_` and `survey_7_` are the figures of the second to the fifth paper.

## Data Release 1

- `all_stars_checked.csv`: all 3,737 stars that the first pass of the search flagged, and what became of each. `detail` names the automatic cuts or the test that it failed. `on_input_list` is 1 for stars that were on a list of planets or candidates before the search started.
- `all_unlisted_signals.csv`: all 796 unlisted repeating signals with Gaia data, and what became of each. The periods are first estimates from the search, and some are multiples of the true period.
- `transit_times.csv`: one fitted mid-transit time per TESS sector. The periods come from these, and `tess_sectors` in `candidates.csv` counts them. `sectors_in_size_fit` counts the sectors whose photometry was used for the planet size. Sector 1751 is a special TESS run on the interstellar comet 3I/ATLAS in January 2026.
- `single_dips.csv`: the single dips, measured one by one in the third check, in the sectors that were used for the planet size. For Ogiebo-22 that is 21 of 34 sectors.
- `second_check_by_sector.csv`: dip depth and position on the sky in each TESS sector, from the second check.
- `third_check_verdicts.csv` and `third_check_report.md`: results of the third check. The report is the working log, so early sections use star numbers and values that later sections replace. The verdict texts also quote numbers from the day each star was checked, and some mass limits in them use the spectra only. The final numbers are in `candidates.csv`.
- `ogiebo2_lamost_velocities.csv`: the published LAMOST velocities of Ogiebo-2 (Zhang et al. 2022, VizieR J/ApJS/258/26) with orbital phase added.

## Data Release 2

Sector 25, camera 3, and sector 26, camera 4.

- `all_stars_checked.csv`: the 362 stars that these fields flagged and that Survey I had not flagged before. `all_unlisted_signals.csv`: the 36 unlisted repeating signals among them.
- `transit_times.csv`, `second_check_by_sector.csv` and `single_dips.csv`: the timing, the second check and the single dips, as in Data Release 1. The last one also has TIC 395524530, whose dips show that only every third one is real.

## Data Release 3

Eleven northern fields from sectors 14 to 19. `fields_searched.csv` lists them.

- `signals_52.csv`: the 52 signals that passed the automatic round, with their periods, planet odds and what became of each. The sizes and odds in it come from that round, before the final fits, so the sizes of the candidates differ a little from the paper.
- `fields_searched.csv`: the number of light curves, flagged signals and unlisted repeating signals in each field. A star seen in two fields counts twice.
- `transit_times.csv`, `single_dips.csv`, `second_check_by_sector.csv` and `third_check_results.csv`: the timing, the single dips, the second check and the third check. They also have TIC 25034331, which stays open.
- `stars_checked_in_four_of_the_fields.csv` and `unlisted_signals_in_four_of_the_fields.csv`: every flagged star and what became of it, for sector 14 camera 2, sector 15 camera 1, sector 16 camera 2 and sector 18 camera 3.
- `stars_checked_in_the_other_seven_fields.csv` and `unlisted_signals_in_the_other_seven_fields.csv`: the same for the seven fields that were searched on a second computer. The programs of that computer, and the code for the planet odds, are in `code/survey_3/second_computer/`.

## Data Release 4

The Ogiebo Survey IV searched 18 northern fields for years of 0.45 to 10 days and looked again at 42 of the 43 earlier fields with gentler cuts. The one left out, sector 16, camera 4, is among the 18.

- `candidates_57_82.csv`: the 26 candidates, the same rows as in `candidates.csv`.
- `fields_searched.csv`: for each of the 18 new fields the number of light curves, the stars checked and the signals, for short and for longer years. "Already listed or judged before" are signals on lists of known planets and candidates or from the first three surveys.
- `signals_102.csv`: 102 signals that passed the automatic round and were on none of our lists, with their planet odds and what became of each. One of them, Ogiebo-63, turned out to have an earlier report. The sizes in it come from that round, before the final fits.
- `published_signals_found_again.csv`: 35 signals of this search, besides Ogiebo-63, that others had published first.
- `transit_times.csv`, `single_dips.csv`, `second_check_by_sector.csv` and `third_check_results.csv`: the timing, the single dips, the second check and the third check, as in Data Release 3.
- `desi_velocities.csv`: the velocities of Ogiebo-61 and Ogiebo-63 from DESI Data Release 1, before and after the shift of the instrument is removed.

## Data Release 5

The Ogiebo Survey V went back to 42 of the 43 fields of Surveys I to III and searched them for years of 2.2 to 10 days.

- `candidates_83_115.csv`: the 33 candidates, the same rows as in `candidates.csv`.
- `fields_searched.csv`: for each of the 42 fields the number of light curves, the stars checked and the signals. "Already listed" are signals on lists of known planets and candidates, "judged before" those that an earlier part of the survey had settled.
- `signals_255.csv`: the 255 signals that passed the automatic round, with their planet odds and what became of each. The paper counts odds rounded to whole percent. The sizes in it come from that round, before the final fits.
- `published_signals_found_again.csv`: 23 of them that others had published first.
- `transit_times.csv`, `single_dips.csv`, `second_check_by_sector.csv` and `third_check_results.csv`: the timing, the single dips, the second check and the third check, as in Data Release 3. New in this release: our own fits leave out dips that TESS covered by less than half and dips under strong scattered light.
- `retimed_periods_1_82.csv` and `retimed_transit_times_1_82.csv`: the periods and transit times of the 81 earlier candidates, measured again with this new rule. No period differs from the published one by more than 1.9 times its error, so `candidates.csv` keeps the published periods.

## Data Release 6

The Ogiebo Survey VI finished the first round in the northern sky in three steps.

- `candidates_116_121.csv`: the six candidates, the same rows as in `candidates.csv`.
- `signals_second_look.csv`: the 18 signals that the gentler rule added and that passed the automatic round, with their planet odds and what became of each. The sizes in it come from that round, before the final fits.
- `signals_without_proof_of_place.csv`: 165 signals of all searches so far that passed the automatic round except for the proof that the dip is on the star, and that Gaia and ZTF allow, with their planet odds and what became of each. One has no odds. `odds_fit_radius_rjup` is the size from the fit of the odds program. The paper counts 172. The other seven were in our earlier papers or in the lists of others already.
- `fields_searched.csv`: for the two new fields the number of light curves, the stars checked and the signals.
- `signals_last_gap.csv`: the 80 signals of these two fields that passed the automatic round, or all of it but the proof of their place, with their planet odds and what became of each.
- `published_signals_found_again.csv`: signals of this part that others had published first.
- `transit_times.csv`, `single_dips.csv`, `second_check_by_sector.csv` and `third_check_results.csv`: the timing, the single dips, the second check and the third check, as in Data Releases 3 and 5. The period of Ogiebo-117 comes from TESS, Gaia and ZTF together, so it differs from a line through its three rows in `transit_times.csv`.

## Data Release 7

The Ogiebo Survey VII went back to signals that had been just below our bar, and began a second search of the northern sky.

- `candidates_122_151.csv`: the 30 candidates, the same rows as in `candidates.csv`.
- `signals_just_below_the_bar.csv`: the 134 signals of Data Releases 3 to 6 with first odds of at least 60% and cautious odds of at least 20% that had not had the full tests and that nobody else had reported when we picked them. The table says what became of each, with the first and the final planet odds.
- `fields_searched_again.csv`: for each of the 19 fields of the second search the star sample, the number of light curves and the signals. Fields of sectors 48 and 49 were searched with the gentler rule too.
- `signals_second_search.csv`: the 163 stars whose signals passed the automatic round of the second search, or all of it but the proof of their place, with their planet odds from that round and what became of each. "New" means that we know of no earlier report. A note says where the first survey had seen the signal and dropped it. Not every signal has odds. `full_tests` gives the result of the full tests where a star had them, and the final odds follow if it passed.
- `our_candidates_in_the_second_search.csv`: the earlier candidates that lie in these fields, one row for each visit, and whether the second search found the right period.
- `star_check.csv`: the radius of every star from its 2MASS brightness beside the one that we use, the LAMOST values where there are any, and the parallaxes and RUWE values of Gaia DR3 and DR4. For the candidates of Survey VII only the RUWE is given.
- `published_signals_found_again.csv`: signals of the second search that others have published.
- `transit_times.csv`, `single_dips.csv`, `second_check_by_sector.csv` and `third_check_results.csv`: the timing, the single dips, the second check and the third check, as in Data Releases 3 and 5.

## Data Release 8, first part

The search goes on. This release will grow until the next paper is out.

- `signals_checked_december_27.csv`: 36 signals that have had the full tests since the seventh paper, one row per star. They come from the last fields of sectors 52 and 47 of the second search, from a gentler rule for the fields of sectors 47 and 50 to 52, and from older signals whose first planet odds were between 50 and 60%. The table has position, period, transit time, size, test results, planet odds and what became of each. Seventeen failed a test. Two are at our bar: TIC 150477269 and TIC 16698008. They get their numbers in the next paper. On the morning of December 27 we knew of no earlier report of them: we had looked in the lists that the seventh paper names, on SkyDex, and in the text files of 109 deposits that Zenodo had received since December 25.

## Light curves

`light_curves/` has one table for each of the 150 candidates, with all bands: `ogiebo_01_tic165157353.csv.gz` is Ogiebo-1. The tables are packed with gzip. pandas opens them as they are, with `pandas.read_csv("light_curves/ogiebo_01_tic165157353.csv.gz")`. Three files that start with `set_aside_` are stars from the appendix of the first paper: TIC 406537067 (published by Benoit), TIC 274928255 (open) and TIC 25034331 (open).

| Column | Meaning |
| --- | --- |
| `bjd_tdb` | time at mid-exposure, BJD in the TDB scale |
| `band` | `TESS`, `Gaia_G`, `Gaia_BP`, `Gaia_RP`, `ZTF_g`, `ZTF_r` or `ZTF_i` |
| `relative_flux` | brightness, divided by its median |
| `error` | error of one measurement |
| `exposure_s` | exposure time in seconds |
| `tess_sector` | TESS sector, empty for the other bands |
| `depth_scale` | multiply the depth of a TESS dip by this to get the depth on the star itself; empty where the sector has no good measurement |

## Code

`code/` holds the scripts, as run. They contain paths from the machine they ran on, so they need changes to run elsewhere. `first_search`, `ecliptic_fields` and `neighboring_fields` belong to Survey I, `survey_2` to Survey II, `survey_3` to Survey III, `survey_4` to Survey IV, `survey_5` to Survey V, `survey_6` to Survey VI and `survey_7` to Survey VII. The folder of each part holds the programs that were new or had changed. The planet odds come from the programs in `code/survey_3/second_computer/odds/`. The final ones, with the final masses, were made by those in `code/survey_4/planet_odds/`. The one star done apart is Ogiebo-41, with `odds_all_sectors.py`. The other folders hold the checks, the bulk Gaia files, the LAMOST velocities and the first paper.

## Notes

- TESS fluxes are aperture photometry from full-frame images, divided by the median of the sector. They are not detrended. Neighboring stars add light, so multiply the depth of a TESS dip by `depth_scale` to get the depth on the star itself.
- In `candidates.csv`, depth ratios compare one band with the common transit model, so 1.0 means that the band agrees with it.
- Ogiebo-66 is TIC 315156720. Its TESS light curves come under the number 2047384039, which the TESS catalog lists as a duplicate of that star.
- `target_fraction_of_tess_light` for Ogiebo-41 to Ogiebo-151 is the share of the light that comes from the star within 1.5 pixels (31 arcseconds) in the TESS images, as measured in the third check.
- Companion masses are estimates from tides on the star and from stacked Gaia RVS spectra. Negative values count as zero in the limits. Until December 28, 2026 the values from the spectra were 1.5 km/s too low because of an error in our code, which Avi Agola found. After the repair they still lie too low by 0.29 ± 0.07 of their error on average, and we do not know why. The mass columns leave this rest uncorrected. The planet odds use the repaired values, raised by 0.29 of their error. Section 6 of the first paper and Section 5 of the others say what a correction of the masses would change. For Ogiebo-2 they do not include the LAMOST velocities, and for Ogiebo-61 and Ogiebo-63 not the DESI velocities. Those set tighter limits at 3 sigma: 6 to 10 Jupiter masses for Ogiebo-2 and about 20 for the other two.
- The test for double stars uses the RUWE of Gaia DR4, with a limit of 1.6. DR4 gives none for Ogiebo-20, 30, 52 and 61. In DR3 their values were 2.41, 1.18, 1.47 and 1.36. The first is above the limit. A companion star 0.27 arcseconds from Ogiebo-20, which DR3 did not list, may be the reason.
- `planet_vs_small_star_sigma`: how much better a planet fits than a small star of the companion's size, from the companion mass and the missing second eclipse. `third_check_planet_vs_small_star_sigma` is a separate estimate of the third check. For Ogiebo-1 to 56 it rests on the check's own tide and velocity measurements, for the others on the second eclipse and the Gaia spectra.
- `planet_vs_hidden_pair_dchi2`: how much better a planet fits than a pair of eclipsing stars hidden in the light. Values below 9 mark weak candidates. This test used the smaller of two dust values, the one from the sky map and Gaia's own for the star. The one exception is Ogiebo-39, where it used the map value although Gaia's is 0.01 magnitudes smaller.
- `planet_odds_pct` and `planet_odds_cautious_pct` rest on assumed rates of planets, brown dwarfs and pairs of stars. They do not confirm a planet, and nobody outside this project has checked the method. They use the combined masses with the repaired values from the Gaia spectra, raised by 0.29 of their error, the offset that is left over all candidates. For Ogiebo-41 they come from `odds_all_sectors.py`, which uses all its TESS sectors; the usual program would keep only one and give 95% and 37%. The odds in `signals_52.csv`, `signals_102.csv`, `signals_255.csv` and the signal tables of Data Release 6 and of the second search in Data Release 7 are those of the automatic round, which chose the signals for the full tests, so they differ from these. They and all other odds of signals that are not candidates still use the masses from before the correction of December 28. For Ogiebo-2, 61 and 63 they do not include the LAMOST and DESI velocities.
- `a_over_rstar_from_transit` comes from the shape of the transit. `a_over_rstar_from_gaia` comes from the period, the mass and the Gaia radius of the star. The paper uses the second one.
- `minimum_mass_roche_mjup` is the lightest a planet of that size and orbit can be without losing gas to its star.
- `axis_ratio_at_1_mjup` is a prediction for a planet of 1 Jupiter mass with Love number h2 = 1.5.
- One Jupiter radius is 71,492 km.

## The other surveys

Jason Peyton's sky surveys are published in the same places: papers on alphaXiv, data [here on GitHub](https://github.com/ogienet), and every find on a wall of [ogiebo.net](https://ogiebo.net).

| Survey | What it looks for | Data | Papers |
| --- | --- | --- | --- |
| Ogiebo Survey | Giant planets that circle close to faint stars | [ogiebo-survey](https://github.com/ogienet/ogiebo-survey) | [I to III](https://www.alphaxiv.org/abs/2612.ogiebo-survey-55-giant-planet-candidates), [IV](https://www.alphaxiv.org/abs/2612.ogiebo-survey-iv-26-giant-planet-candidates), [V](https://www.alphaxiv.org/abs/2612.ogiebo-survey-v-33-giant-planet-candidates), [VI](https://www.alphaxiv.org/abs/2612.ogiebo-survey-vi-six-giant-planet-candidates), [VII](https://www.alphaxiv.org/abs/2612.ogiebo-survey-vii-30-giant-planet-candidates) |
| Marion Survey | Small, rocky planets, best of all with mild light | [marion-survey](https://github.com/ogienet/marion-survey) | [I](https://www.alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates), [II](https://www.alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2), [III](https://www.alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2), [IV](https://www.alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited) |
| Peyton Survey | Oddities: stars, galaxies, radio light and spacecraft pictures that fit no pattern | [peyton-survey](https://github.com/ogienet/peyton-survey) | [I](https://www.alphaxiv.org/abs/2612.peyton-survey-unseen-lens-dusty-star-oddities), [II](https://www.alphaxiv.org/abs/2612.peyton-survey-2-euclid-ring-galaxies), [III](https://www.alphaxiv.org/abs/2612.peyton-survey-3-ugc-3911-lobes-silk-nebula), [IV](https://www.alphaxiv.org/abs/2612.peyton-survey-4-euclid-bent-galaxies), [V](https://www.alphaxiv.org/abs/2612.peyton-survey-5-euclid-ring-galaxies), [VI](https://www.alphaxiv.org/abs/2612.peyton-survey-6-dim-lobes-steep-radio-clouds), [VII](https://www.alphaxiv.org/abs/2612.peyton-survey-7-roman-strange-galaxies), [VIII](https://www.alphaxiv.org/abs/2612.peyton-survey-8-strange-galaxies-reticulum), [X](https://www.alphaxiv.org/abs/2612.peyton-survey-10-lens-candidates-reticulum), [XI](https://www.alphaxiv.org/abs/2612.peyton-survey-11-moving-stars-new-lights) |
| Maxwell Survey | Small, rocky planets. It goes on where the Marion Survey ends | [maxwell-survey](https://github.com/ogienet/maxwell-survey) | [I](https://www.alphaxiv.org/abs/2612.maxwell-survey-i-small-planets-kepler-orange-dwarfs) |
| Clofine Survey | Things close to home, such as lost asteroids and comets near the Sun | [clofine-survey](https://github.com/ogienet/clofine-survey) | [I](https://www.alphaxiv.org/abs/2612.clofine-survey-i-lost-asteroids-impact-risk-list) |

**To cite a find,** give its number and the paper that lists it. `CITATION.cff` has the details, and GitHub shows them under "Cite this repository".

## Sources

TESS (MAST: TGLC light curves and TESScut), Gaia DR4 (ESA archive), ZTF DR23, LAMOST (VizieR), DESI DR1 (Astro Data Lab and data.desi.lbl.gov), ExoFOP, NASA Exoplanet Archive, AAVSO VSX, VizieR.

## License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the data, figures, texts and code. You may use and share them if you credit the Ogiebo Survey (Jason Peyton) and link to the papers. The measurements come from public archives, which ask for their own credit: NASA TESS and TGLC (Han & Brandt 2023) through MAST, ESA Gaia DR4, ZTF through IRSA, LAMOST, and DESI.
