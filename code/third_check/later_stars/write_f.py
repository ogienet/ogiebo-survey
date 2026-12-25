# job 4: last nine stars. Appends 9 rows to verdicts.csv and "Addendum 3" to results.md, writes dips_east2.csv and hidden_all39.csv. Safe to rerun (replaces its own section and rows only).
import sys, csv; sys.path.insert(0,'/home/claude/skeptic3/code16'); from final import *
D=B+'data_f/'; TE_=[308025598,116246863,115967979,29289821,274928255,85461306,157365014]; TS=[76039948,129864050,73487492,186384634,236960962,388135363,5672515,201041230,440825607]
sg=lambda c: np.sign(c)*np.sqrt(abs(c)); rg=lambda a,b: f'{a:.2f}' if f'{a:.2f}'==f'{b:.2f}' else f'{a:.2f}-{b:.2f}'
def wm(d,e): w=1/np.asarray(e)**2; return (w*np.asarray(d)).sum()/w.sum(),1/np.sqrt(w.sum())
def fine(o,ts,ff='fine.csv',bf='base.csv',sf='second_small.csv'):
    f=pd.read_csv(o+ff); bs=pd.read_csv(o+bf).set_index('tic'); s2=pd.read_csv(o+sf).groupby('tic').first(); out=[]
    for t in ts:
        q=f[f.tic==t]; a=q.loc[q.tot.idxmin()]; b=q.loc[q.tot2.idxmin()]; al=q[q.tot<9]; pa=al[al.tot2<9]; mm=lambda c,z: (z[c].min(),z[c].max()) if len(z) else (np.nan,np.nan)
        out.append(dict(tic=t,name=NM.get(t,f'TIC {t}'),mag_above_main_sequence=-bs.loc[t].dMS,dchi2_dip_only=a.tot,msun_dip_only=a.MB,share_dip_only=a.fT,dchi2_with_second_eclipse=b.tot2,msun_with=b.MB,share_with=b.fT,hider_radius_rj=b.Rc,hider_msun=b.mc,second_eclipse_needed_pct=b.pred,phase05_depth_pct=s2.loc[t].s,phase05_err_pct=s2.loc[t].es,dip_alone_allows_msun_low=mm('MB',al)[0],dip_alone_allows_msun_high=mm('MB',al)[1],rj_low=mm('Rc',al)[0],rj_high=mm('Rc',al)[1],needs_low_pct=mm('pred',al)[0],needs_high_pct=mm('pred',al)[1],pair_allowed_msun_low=mm('MB',pa)[0],pair_allowed_msun_high=mm('MB',pa)[1],pair_of_stars_excluded=not len(pa)))
    return pd.DataFrame(out)
A=pd.concat([fine(B+'data16/',ORD16),fine(B+'data7/',ORD7),fine(B+'data_e/',TE_),fine(D,TS)],ignore_index=True); G=fine(D,TS,'dustgaia/fine.csv','dustgaia/base.csv').set_index('tic'); A['dchi2_with_second_eclipse_gaia_dust']=A.tic.map(G.dchi2_with_second_eclipse)
AL={}
for f in ('data16/','data7/','data_e/','data_f/'):
    for r in pd.read_csv(B+f+'allev.csv').groupby('tic'): q=r[1]; AL[int(r[0])]=q.loc[q['all'].idxmin()]
AG={int(t):q.loc[q['all'].idxmin()] for t,q in pd.read_csv(D+'allev_gaia.csv').groupby('tic')}
A['dchi2_all_evidence']=A.tic.map({t:r['all'] for t,r in AL.items()}); A['msun_all_evidence']=A.tic.map({t:r.MB for t,r in AL.items()}); A['dchi2_all_evidence_gaia_dust']=A.tic.map({t:r['all'] for t,r in AG.items()}); A.round(3).to_csv(B+'hidden_all39.csv',index=False); h=A.set_index('tic')
s1=pd.read_csv(D+'single2.csv').set_index('tic'); ev=pd.read_csv(D+'events2.csv'); ap=pd.read_csv(D+'aper.csv'); pr=pd.read_csv(D+'pairs.csv'); sm=pd.read_csv(D+'small.csv').set_index('tic'); rot=pd.read_csv(D+'rot.csv').groupby('tic')[['ampP','typ']].median(); tw=pd.read_csv(D+'twin3.csv'); td=pd.read_csv(D+'tide_own.csv').set_index('tic')
def tide(t): r=td.loc[t]; m=sm.loc[t].m*1047.6*r.ppm_per_mj; return ((m-r.ppm)/r.eppm)**2-((r.ppm_per_mj-r.ppm)/r.eppm)**2
tot={t:sm.loc[t].tot+tide(t) for t in TS}; bt={t:tw[tw.tic==t].tot.min() for t in TS}
e=ev[(ev.fI>0)|(ev.fL>0)|(ev.fR>0)][['tic','sec','n','tc','A','e','fI','fL','fR','full']].copy(); e.insert(0,'name',[f'TIC {t}' for t in e.tic]); e.columns=['name','tic','sector','epoch_n','mid_btjd','depth_pct','depth_err_pct','dip_coverage','before_coverage','after_coverage','enough_clean_data']; e.round(4).to_csv(B+'dips_east2.csv',index=False)
L=[]; P=L.append
P("\n\n---\n\n# Addendum 3: the last nine stars\n\nTIC 76039948, 129864050, 73487492, 186384634, 236960962, 388135363, 5672515, 201041230 and 440825607. Same tests, same +9 threshold (`code16/` with `SKSET=f`, data in `data_f/`). Changes, applied to all 39 stars where they matter:\n\n- **Clock** (these nine only): refitted to the TESS dips of each sector. The listed one was 5 minutes late for 73487492 in S58 and S85, and its period was slightly long for 236960962.\n- **Gaia depths** are now protected against glitches: outside the dips 0.3% of G, 3% of BP and 8% of RP passages are far off. One in-dip G reading of 186384634 was such a glitch (6.7% deep while BP and RP brightened).\n- **Dust**: tested with two values, the sky map and Gaia's own. For 388135363 the map (0.57) counts dust behind the star and would make it bluer than its temperature allows, so Gaia's 0.42 is used.\n- **All evidence**: for undecided stars I add my own tide measurement (injected tides come back at 92-105%) and the Gaia spectra, at every hidden-star mass, not only at the best one.\n")
P("## C1. Every single dip\n\nEach depth is in `dips_east2.csv`.\n\n| TIC | clean dips | >3 sig | 2-3 sig | low (expected) | mean depth % | chi2/dof | missing share | dropped for scattered light (their mean depth) | odd / even depth |\n|---|---|---|---|---|---|---|---|---|---|")
for t in TS:
    r=s1.loc[t]; u=ev[(ev.tic==t)&ev.full]; o=wm(u[u.n%2!=0].A,u[u.n%2!=0].e); v=wm(u[u.n%2==0].A,u[u.n%2==0].e); P(f"| {t} | {int(r.n)} | {int(r.n3)} | {int(r.n23)} | {int(r.n2)} ({r.exp2:.1f}) | {r.m:.3f}+-{r.em:.3f} | {r.chi:.0f}/{int(r.dof)} | <{100*r.f95:.1f}% | {int(r.ndrop)}"+(f" ({r.mdrop:.2f}+-{r.edrop:.2f})" if r.ndrop else '')+f" | {o[0]:.2f}+-{o[1]:.2f} / {v[0]:.2f}+-{v[1]:.2f} ({(o[0]-v[0])/np.hypot(o[1],v[1]):+.1f} sig) |")
P(f"\nTogether {int(s1.n.sum())} clean dips, {int(s1.n2.sum())} low where noise predicts {s1.exp2.sum():.0f}. No star skips a dip. One dip lies beyond 3 sigma, 1.9 expected: 388135363 at BTJD 3629.03 (2.11+-0.25, too deep), in scattered light at 5 times that sector's usual level.\n\nNot used: 388135363 S16 (no signal) and S24 (detector edge 4 pixels away, as you said), 236960962 S51 and S58 (off the light-sensitive pixels). With my extraction the dip times of 388135363 are linear too (chi2 6.3 for 9).\n")
P("## C2. Is the dip on the star?\n\n| TIC | corrected depth at 1.0 / 2.0 / 3.0 px | absolute dip, 3.0 minus 1.0 px | dip position minus star, E / N arcsec | Gaia G depth of the star itself (passages in the dip) |\n|---|---|---|---|---|")
for t in TS:
    a=ap[ap.tic==t].set_index('r'); g=pd.read_csv(f'{D}growth_{t}.csv').set_index('r').loc[3.0]; d=pd.read_csv(f'{D}diffim_{t}.csv'); x=wm(d.offE,np.hypot(d.eE,.3)); y=wm(d.offN,np.hypot(d.eN,.3)); q=pr[(pr.tic==t)&(pr.band=='g')]; gt=f"{q.iloc[0].A:.2f}+-{q.iloc[0].eA:.2f}% ({int(q.iloc[0].n)})" if len(q) else "one passage, 1.9% below the star's level 18 days earlier"
    P(f"| {t} | {a.loc[1.0].cor:.2f}+-{a.loc[1.0].ecor:.2f} / {a.loc[2.0].cor:.2f}+-{a.loc[2.0].ecor:.2f} / {a.loc[3.0].cor:.2f}+-{a.loc[3.0].ecor:.2f} | {g.d:+.2f}+-{g.ed:.2f} | {x[0]:+.2f}+-{x[1]:.2f} / {y[0]:+.2f}+-{y[1]:.2f} | {gt} |")
P("""
No absolute dip grows with aperture. Gaia confirms the dip on the star itself for all but 73487492 and, more loosely, 201041230. ZTF sees both dips at the star's position (r 3.7+-0.3% and 1.7+-0.2%).

| TIC | neighbour | needs | TESS | Gaia, resolved |
|---|---|---|---|---|
| 129864050 | 36.5", 3.2 times brighter | 0.8% | 0.0+-0.1% | - |
| 129864050 | 14.7" | 37% | -2.9+-1.5% | - |
| 201041230 | 5.4" | 17% | -2.5+-3.6% | -1.0+-1.2% |
| 388135363 | 7.4" | 10% | -1.4+-2.7% | +0.5+-0.8% |
| 236960962 | 6.6" | 20% | -3.2+-2.5% | +1.2+-1.4% |
| 236960962 | 16.3" | 19% | -3.6+-3.4% | +2.4+-1.6% |
| 440825607 | 6.4" | 16% | -3.5+-3.6% | -0.3+-0.8% |
| 440825607 | 14.2" | 4% | -0.6+-0.5% | +0.2+-0.2% |
| 73487492 | 0.27", same motion: probably bound | 61% (TESS), 70% (G) | too close | too close |

**73487492's companion cannot make the dip.** I agree with you. It gives 5% of the G light and 6 to 7% of the target's TESS light. A pair of ordinary stars cannot lose more than about half its light in an eclipse. Dip shape (too short) and colours reject it as well, by +72 or more. It dilutes the dip, so the planet is about 3% larger than without it.

I searched Gaia's source-environment table, which holds such companions, for all 39 stars. It lists one within 5 arcsec for four: this star and three already known (29289821, 149395591, Ogiebo-14). An empty entry is no proof that a star is single.
""")
P("## C6. Hidden stars\n\nWith the second eclipse; two dust values. 'All evidence' adds my tide and the spectra.\n\n| TIC | above main sequence (mag) | dip alone | with second eclipse, map dust | same, Gaia dust | all evidence, map / Gaia dust | pair of stars |\n|---|---|---|---|---|---|---|")
for t in TS:
    r=h.loc[t]; al=AL.get(t); ag=AG.get(t); ex=r.pair_of_stars_excluded; txt='not needed' if al is None else f"{al['all']:+.1f}"+(f" / {ag['all']:+.1f}" if ag is not None else ''); P(f"| {t} | {r.mag_above_main_sequence:+.2f} | {r.dchi2_dip_only:+.1f} | {r.dchi2_with_second_eclipse:+.1f} ({r.msun_with:.2f} Msun, {100*r.share_with:.0f}% of light, crossed by a {r.hider_msun:.2f} Msun star) | {r.dchi2_with_second_eclipse_gaia_dust:+.1f} | {txt} | {'excluded' if ex else '**NOT excluded**'} |")
x5,x2,x4,x3=[AL[t] for t in (5672515,201041230,440825607,388135363)]; g5,g2,g4=[AG[t] for t in (5672515,201041230,440825607)]
P(f"""
Four stars keep a living impostor:

- **201041230**: everything hangs on the dust. With the map value (E(B-V) 0.49) the star is 0.85 mag too bright and a hidden pair fits much better than a planet ({x2['all']:+.1f}). With Gaia's value (0.62) the star is nearly normal and the two roughly tie ({g2['all']:+.1f}).
- **440825607**: the same, less extreme ({x4['all']:+.1f} with 0.20, {g4['all']:+.1f} with 0.33). Setting it aside as too bright was not wrong, but dust may explain it. Twins at twice the period are not excluded either ({bt[440825607]:+.1f}; spectra dlnL -2.5 in your test, -2.3 in mine).
- **5672515**: little dust here, and its metals explain only about 0.3 of the 0.56 mag. A {x5.MB:.2f} Msun star with {100*x5.fT:.0f}% of the light, crossed by a {x5.mc:.2f} Msun star, fits better than a planet ({x5['all']:+.1f}; {g5['all']:+.1f} with Gaia's dust). The spectra lean the same way (dlnL +2; a single star should give -2.7+-1.8).
- **388135363**: a {x3.MB:.2f} Msun star with {100*x3.fT:.0f}% of the light, crossed by a {x3.mc:.2f} Msun star, is worse by only {x3['all']:+.1f}. Heavier hidden stars fit the dip better, but my tide (169+-73 ppm, they need about 530) and the spectra rule them out. My tide equals 8.8+-3.8 MJ on the seen star, against 24.5+-8.1 in your run.

For the first three the data ask for extra light, not for an impostor as such: a planet on the brighter star of an unresolved double fits about as well as a hidden pair.

**76039948**, attacked hardest: 121 of 121 dips above 3 sigma, odd and even equal, position within 0.3 arcsec. The hidden pair is worse by {h.loc[76039948].dchi2_with_second_eclipse:+.1f}, and by {AL[76039948]['all']:+.1f} with all evidence. The first number stays between +12.7 and +17.6 for three apertures, two limb-darkening choices and any one sector left out; only a deliberately unfair limb-darkening mismatch brings it to +8.9. Twins are out by {bt[76039948]:+.0f}, a same-size star by {sg(tot[76039948]):.0f} sigma.

**129864050** and the LAMOST binary probability of 79% (Jing 2025, your information; I have not read the paper): it may well be a double, but the second star does not make the dip. A hidden pair is worse by {h.loc[129864050].dchi2_with_second_eclipse:+.0f}, twins at twice the period by {bt[129864050]:+.0f}. Unseen light would make the planet larger, not remove it.

Twin stars at 2P, worse than a planet by: """+', '.join(f"{t} {bt[t]:+.0f}" for t in TS)+""". The low values for 201041230 and 440825607 are for twins giving about 30% of the light and come from the brightness term; the dip shape alone is worse by +17 and +7. The spectra tests, yours and mine, cover only twins that give all the light.
""")
P("### A small star of the planet's size, on the seen star\n\nPositive = planet preferred. Tides are my own here.\n\n| TIC | size RJ = mass Msun | second eclipse + velocities | tides: mass measured, MJ | all together | spin period (dips masked) |\n|---|---|---|---|---|---|")
SP={5672515:'about 14 d',73487492:'15.6 d, the same in g and r',201041230:'none secure',129864050:'25.6 d (r and Gaia)',76039948:'about 22 d, weak',186384634:'22.2 d, the same in g and r, strong',388135363:'none secure',236960962:'23.6 d, the same in g, r and Gaia, strong',440825607:'none secure'}
for t in TS: r=sm.loc[t]; P(f"| {t} | {r.Rp:.2f} = {r.m:.3f} | {sg(r.tot):+.1f} sig | {td.loc[t].mj:+.0f}+-{td.loc[t].emj:.0f} | {sg(tot[t]):+.1f} sig | {SP[t]} |")
P("""
## All 39 stars

`hidden_all39.csv` replaces `hidden_all30.csv` and table A6; all 39 stars went through the same final code. No earlier verdict changes. WEAK in total: 155011790, Ogiebo-6, 116246863, 274928255, 157365014, 5672515, 201041230, 388135363, 440825607.

## Not checked

- The LAMOST result for 129864050. Whether the three over-bright stars are doubles: that needs a spectrum or a sharp image.
- 76039948 and 73487492 have no usable same-night Gaia comparison in a dip.
- The dust: neither value is proven. The Gaia spectra are too weak to settle the temperature.

## Verdicts

PASS: 76039948, 129864050, 73487492, 186384634, 236960962. WEAK: 388135363, 5672515, 201041230, 440825607. None killed.
""")
R=open(B+'results.md').read(); i=R.find('\n\n---\n\n# Addendum 3'); R=R[:i] if i>0 else R; open(B+'results.md','w').write(R.rstrip('\n')+'\n'.join(L))
Q='Two spectra at opposite quarter phases'; H=lambda t: h.loc[t].dchi2_with_second_eclipse; k6=ev.query('tic==236960962').full.sum()
V={76039948:('PASS',f"Nothing serious; the strongest of its batch. Best hidden pair is worse by {H(76039948):+.0f} ({AL[76039948]['all']:+.0f} with tide and spectra); a same-size star is disfavoured at {sg(tot[76039948]):.0f} sigma. Only one Gaia passage fell in a dip.","Precise velocities for the mass (3-sigma limit in hand 55 MJ)."),
129864050:('PASS',f"A LAMOST study (Jing 2025, reported by the coordinator) gives it a 79% binary probability. A second star would not be the source of the dip: best hidden pair {H(129864050):+.0f}, twins at twice the period {bt[129864050]:+.0f}, twin spectra test dlnL -28 (coordinator). It would make the planet larger. A star 3.2 times brighter 36 arcsec away is flat (0.0+-0.1%, needs 0.8%).","A sharp image or a good spectrum for the companion, then precise velocities."),
73487492:('PASS',f"Gaia lists a second source 0.27 arcsec away (G 19.3, same motion). It gives 5% of the G light, so it would have to lose about 70% of its light in G (61% in TESS), more than an eclipse in a pair of ordinary stars can take; dip shape and colours reject it too (+72 or worse). It makes the planet about 3% larger. Best hidden pair {H(73487492):+.0f}. Gaia is too noisy to confirm the dip; ZTF sees it at the star (r 3.7+-0.3%).",Q+" (a star gives +-21 km/s); a sharp image of the companion."),
186384634:('PASS',f"The dip alone allows a hidden 0.57 Msun star, just ({h.loc[186384634].dchi2_dip_only:+.1f}); the missing second eclipse excludes a pair ({H(186384634):+.0f}). A same-size star is disfavoured at {sg(tot[186384634]):.1f} sigma, and the star spins in 22.2 d, not locked to its 1.44 d orbit.",Q+" (a star gives +-17 km/s)."),
236960962:('PASS',f"Crowded: the nearest star, 6.6 arcsec away, needs a 20% dip and is flat (TESS -3.2+-2.5%, Gaia +1.2+-1.4%). Best hidden pair {H(236960962):+.0f}. A same-size star is disfavoured at {sg(tot[236960962]):.1f} sigma, and the star spins in 23.6 d, not locked. Scattered light spoils 49 of 197 dips; those left are normal.",Q+" (a star gives +-18 km/s)."),
388135363:('WEAK',f"A hidden {x3.MB:.2f} Msun star giving {100*x3.fT:.0f}% of the light, crossed by a {x3.mc:.2f} Msun star, is worse by only {x3['all']:+.1f} with all evidence. Heavier hidden stars fit the dip better ({H(388135363):+.1f}) but are excluded by the tide (169+-73 ppm seen, about 530 needed) and the spectra.","One good spectrum (a quarter of the light with lines shifting by 28 km/s). Two colours do not help: g and i depths would differ by 0.1% only."),
5672515:('WEAK',f"0.56 mag too bright with little dust; its metals explain about 0.3 of that. A hidden {x5.MB:.2f} Msun star giving {100*x5.fT:.0f}% of the light, crossed by a {x5.mc:.2f} Msun star, fits better than a planet ({x5['all']:+.1f}; {g5['all']:+.1f} with Gaia's dust), and the spectra lean the same way. A planet on the brighter star of a double fits almost as well.","One good spectrum: a second set of lines with about 40% of the light, shifting by 25 km/s."),
201041230:('WEAK',f"Everything hangs on the dust. With the sky-map value the star is 0.85 mag too bright and a hidden pair fits much better than a planet ({x2['all']:+.1f}); with Gaia's value they roughly tie ({g2['all']:+.1f}). A planet on the brighter star of a double fits as well as the pair.","One good spectrum: it fixes the temperature, so the dust, and shows a second set of lines (35-40% of the light, shifting by 23 km/s) if there is one."),
440825607:('WEAK',f"0.81 mag too bright with the sky-map dust, 0.4 with Gaia's. A hidden pair scores {x4['all']:+.1f} or {g4['all']:+.1f} against a planet. Twins at twice the period are not excluded either ({bt[440825607]:+.1f}, spectra dlnL -2.5). Gaia spectra too faint to help.","One good spectrum: temperature, and a second set of lines if there is one.")}
rows=list(csv.reader(open(B+'verdicts.csv'))); hd=rows[0]; keep=[r for r in rows[1:] if int(r[0]) not in TS]
with open(B+'verdicts.csv','w',newline='') as f: w=csv.writer(f); w.writerow(hd); w.writerows(keep+[[str(t),*V[t]] for t in TS])
print(len(keep),'+',len(TS),'rows | dips_east2',len(e),'| hidden_all39',len(A),'| not excluded:',list(A[~A.pair_of_stars_excluded].name)); print('small star sigma',{t:round(float(sg(tot[t])),1) for t in TS})
