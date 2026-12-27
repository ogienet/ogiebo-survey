"""numbers of Survey VI that come from the search logs: typed from the printouts on the laptop (second look, unproven signals, last gap) and from the cloud lists"""
# second look: signals that the gentler rule let through, unlisted ones, and different signals left after images, Gaia and ZTF (gentle10, gentle18L, gentle18S; log_B, log_C, C_*.csv)
SL=dict(passed=672+644+909,new=642+601+862,left=18,published=[219788793,311233691,224608257,185337274,359587976],otherperiod=[240616468],own=[353778520,230027651,1978857393,336389250],
        fresh={305563539:(16.6,8.5),251788533:(99.9,98.9),252842756:(5.1,4.3),367792591:(66.7,1.3),331651037:(98.7,72.9),364637357:(44.6,13.5),270818150:(24.1,4.8),331650591:(56.2,28.9)})
# TIC 359587976 (odds 71.7 and 47.2) and TIC 328815057 are on the list that Peter Knowles posted on December 26, 2026 (doi:10.5281/zenodo.25672450)
# signals of all northern searches that passed every automatic test except the proof on the star
UN=dict(all=767,allowed=172,odds=163,good=[127505862,198417417,235684964,328815057,337417698,376917813,399444027,417663274,418184051,433877514,469529048,1718010948])
# last gap: sector 44, cameras 2 and 3 (filled when the search is done)
GAP=dict(lc=1753773,passed=2212,known=113,left=41,allowed=39,good=3,new_odds=[207012440,386744543,171196458])
ROTH='https://arxiv.org/abs/2604.18579'
def _gap(g):
    from mk5 import NUM; num,lst,NEW=g['num'],g['lst'],sorted(g['NEW'],key=NUM.get); G=GAP
    return (f"Two fields of the ecliptic belt were still missing: cameras 2 and 3 of sector 44, in Taurus and Gemini. We searched {G['lc']:,} light curves there for years of 0.45 to 10 days, with the first rule and then with the gentler one. Of {G['passed']:,} signals {G['known']} were on our lists of known ones. After the automatic round {G['left']} signals pass every test. Another {G['allowed']} lack only the proof of their place, and Gaia and ZTF allow them. We estimated the odds of all but one of these {G['left']+G['allowed']}, and six reach the bar. The exception gave no odds, because its own TESS pixels show no dip. TIC 245793449 and TIC 719283047 are in the list of the T16 planet hunt ([Roth et al. 2026]({ROTH})). TIC 95954910 stays open, as in the third paper, because a second star lies 0.35 arcseconds away. TIC 171196458 fails the full tests (Appendix). The last {num(len(NEW))} are candidates: {lst(NEW)}.")
GAP['text']=_gap
GAP['credits']=f"""
- The T16 planet hunt ([Roth et al. 2026]({ROTH})) lists TIC 245793449 with a period of 3.4261 days. We find 3.4142 days with more TESS sectors. It also has our signals of TIC 264597989, 302419958 and 438403367, and that of TIC 719283047 (2.3001 days) under a star 2.1 arcseconds away.
- TIC 6082653, 87147890, 116070663 and 353302576 are on the list of Knowles (2026) too."""
GAP['set_aside']=[(245793449,3.41420,'Published','Roth et al. 2026, with a period of 3.4261 days.'),(719283047,2.30012,'Published','Roth et al. 2026, under a star 2.1 arcseconds away.'),(95954910,2.25432,'Open','A second star lies 0.35 arcseconds away, 3.5 magnitudes fainter. It was open in the third paper too.'),(171196458,3.02460,'Rejected','Its Gaia spectra swing by 27 ± 5 km/s with the period of the dips. No planet does that. The tides show no heavy companion (1 ± 14 Jupiter masses), so the cause of the swing is unclear.')]
GAP['refs']=[f'Roth, J. T., et al. 2026, the T16 planet hunt, ApJS, 284, 19. [arXiv:2604.18579]({ROTH})']
GAP['open']=' Another 73 signals of the last gap missed it as well. Their odds are in Data Release 6.'

SLODDS=dict(SL['fresh']); SLODDS[359587976]=(71.7,47.2)   # planet odds of the second look, in per cent

# tables of Data Release 6 for the two new fields
GAP['fields']=[dict(field='sector 44 camera 2',light_curves_searched=767541,years_0p45_to_2p2_d_stars_checked=1098,years_0p45_to_2p2_d_signals=410,years_0p45_to_2p2_d_unlisted=402,years_2p2_to_10_d_stars_checked=733,years_2p2_to_10_d_signals=424,years_2p2_to_10_d_unlisted=381,gentler_rule_more_signals=170,gentler_rule_unlisted=165),
    dict(field='sector 44 camera 3',light_curves_searched=986232,years_0p45_to_2p2_d_stars_checked=1371,years_0p45_to_2p2_d_signals=479,years_0p45_to_2p2_d_unlisted=470,years_2p2_to_10_d_stars_checked=858,years_2p2_to_10_d_signals=519,years_2p2_to_10_d_unlisted=476,gentler_rule_more_signals=210,gentler_rule_unlisted=205)]
assert sum(f['light_curves_searched'] for f in GAP['fields'])==GAP['lc'] and sum(f[k] for f in GAP['fields'] for k in ('years_0p45_to_2p2_d_signals','years_2p2_to_10_d_signals','gentler_rule_more_signals'))==GAP['passed'] and GAP['passed']-sum(f[k] for f in GAP['fields'] for k in ('years_0p45_to_2p2_d_unlisted','years_2p2_to_10_d_unlisted','gentler_rule_unlisted'))==GAP['known']
_T16={245793449:'Roth et al. 2026 (T16), with a period of 3.4261 days',719283047:'Roth et al. 2026 (T16), under TIC 719283044, 2.1 arcsec away',264597989:'Roth et al. 2026 (T16)',302419958:'Roth et al. 2026 (T16)',438403367:'Roth et al. 2026 (T16)'}
_KN={t:'Knowles 2026' for t in (6082653,87147890,116070663,353302576)}
_OWN={95954910:('open','open in the third paper too: second star 0.35 arcsec away'),239665107:('open','in Data Release 5 too, planet odds below the bar'),294463027:('open','in Data Release 5 too, planet odds below the bar'),70546447:('open','in Data Release 5 too, planet odds below the bar'),70551666:('open','in Data Release 5 too, planet odds below the bar'),294499043:('rejected','in the first paper too'),171196458:('rejected','Gaia spectra swing by 27 +- 5 km/s with the period of the dips'),356909733:('open','no odds: its own TESS pixels show no dip')}
def _signals():
    import mk5 as M
    od={int(l.split()[0]):l.split()[1:] for l in open('/home/claude/p6/gap_odds.txt') if l.strip()}; R=[]
    for l in open('/home/claude/s6/gap_all.txt'):
        v=l.split()
        if not v: continue
        t=int(v[0]); a,b=od.get(t,('','')); c=lambda x:x if x=='' else min(99.9,float(x))
        r,n=(M.NAME[t],'') if t in M.NAME else ('published',_T16[t]) if t in _T16 else ('published',_KN[t]) if t in _KN else _OWN.get(t,('open','planet odds below the bar'))
        R.append(dict(tic=t,field='sector 44 camera '+v[9][-1],ra_deg=v[2],dec_deg=v[3],tess_mag=v[4],period_d=v[5],first_depth_pct=round(100*float(v[8]),3),first_radius_rjup=v[10],dip_on_star_sigma=v[11],passed_every_test='yes' if v[12]=='p' else 'all but the proof of place',planet_odds_pct=c(a),planet_odds_cautious_pct=c(b),result=r,note=n))
    return sorted(R,key=lambda q:q['tic'])
GAP['signals']=_signals()
def _pub(t,P,by,src,note='',same='yes'): return dict(tic=str(t),our_period_d=f'{P:.6f}',passed_our_tests='automatic round only',same_star=same,published_by=by,source=src,note=note)
_z='https://doi.org/10.5281/zenodo.25672450'
GAP['published']=[_pub(245793449,3.414196,'Roth et al. 2026 (T16)',ROTH,'T16 planet hunt, published period 3.4261 days'),_pub(719283047,2.300121,'Roth et al. 2026 (T16)',ROTH,'T16 planet hunt, under TIC 719283044, 2.1 arcsec away','no'),_pub(302419958,5.175529,'Roth et al. 2026 (T16)',ROTH,'T16 planet hunt'),_pub(438403367,5.219469,'Roth et al. 2026 (T16)',ROTH,'T16 planet hunt'),_pub(264597989,1.742390,'Roth et al. 2026 (T16)',ROTH,'T16 planet hunt'),
    _pub(6082653,2.508584,'Knowles 2026',_z),_pub(87147890,3.353637,'Knowles 2026',_z),_pub(116070663,5.405152,'Knowles 2026',_z),_pub(353302576,3.281741,'Knowles 2026',_z)]
