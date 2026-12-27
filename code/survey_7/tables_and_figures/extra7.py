"""notes on single stars, the table of signals set aside, and the text of the second search"""
import numpy as np,pandas as pd,json,os
def EXTRA(g):
    ST,t5,T,D2,O,W,X,HP,num,N,SC=(g[k] for k in 'ST t5 T D2 O W X HP num N SC'.split()); r=lambda t:T.loc[t]; o={}; AX=g['AX']
    ir={int(a):float(b) for a,b in zip(SC['new'].tic,SC['new'].ratio)} if 'new' in SC else {}
    from hand7 import weakpair
    wp=lambda t:f"A second star that gives {weakpair(ST,t)[0]:.0f}% of the light could be the one that dims, and the body in front of it would be {weakpair(ST,t)[1]:.1f} Jupiter radii wide."
    t=385342398
    if t in T.index: o[t]=f"**@{t}@** had reached the bar before, but the first paper left it open because of a faint second dip half an orbit after the first, at 4σ in the light curves of that search. A second dip would point to a star as the companion. In our full tests the second dip is weaker: {D2.sec[t]:.2f} ± {D2.esec[t]:.2f}% in the second check and 0.08 ± 0.03% in the third, about 2.5σ in both. Our own fit gives {t5.sec[t]:.1f}σ. The transit times of sectors 58 and 59 differ by 6.4 ± 1.9 minutes in our fit and by 5.0 ± 1.4 in the third check. In the second check, whose photometry is rougher here, they differ by half an hour. The errors in Table 2 are scaled up for this. A double star 25 arcseconds away may disturb the TESS light. New transits from the ground would settle both points. It has the tightest mass limit here, {r(t).lim3:.0f} Jupiter masses, but it is weak. {wp(t)}"
    t=357868357
    if t in T.index: o[t]=f"**@{t}@** has the hottest and largest star of the {num(N)}, {r(t).Teff:.0f} K and {r(t).Rs:.1f} solar radii, and with {r(t).Rp:.1f} Jupiter radii the largest companion. It is weak. {wp(t)} The star gives only {100*ST.sh.c15[t]:.0f}% of the light in its TESS pixels, but Gaia and ZTF show the dip on it at {t5.onstar[t]:.0f}σ. The mass limit, {r(t).lim3:.0f} Jupiter masses, does not exclude a small star."
    t=72361942
    if t in T.index: o[t]=f"**@{t}@** has data from three TESS sectors only. It is weak. For its color we have too few comparison stars, so the test against a hidden pair could not use its brightness. {wp(t)}"+(f" The infrared check of Section 6 gives a star {100*(1-ir[t]):.0f}% smaller, and then the planet has {r(t).Rp*ir[t]:.1f} Jupiter radii, not {r(t).Rp:.1f}." if t in ir and abs(ir[t]-1)>.1 else '')
    t=116738597
    if t in T.index: o[t]=f"**@{t}@** is weak too. {wp(t)} It also has data from three TESS sectors only."+(f" The infrared check gives a star {100*(1-ir[t]):.0f}% smaller, and a planet of {r(t).Rp*ir[t]:.1f} Jupiter radii instead of {r(t).Rp:.1f}." if t in ir and abs(ir[t]-1)>.1 else '')
    t=275042176
    if t in T.index: o[t]=f"**@{t}@** has a slightly brighter star 7.1 arcseconds away, and the two share their TESS pixels. The star itself gives {100*ST.sh.c15[t]:.0f}% of the light there. Gaia and ZTF show the dip on it at {t5.onstar[t]:.1f}σ, and the TESS images of {int(t5.nt[t])} sectors put the lost light {D2.off[t]:.1f} arcseconds from it."
    t=120258455
    if t in T.index: o[t]=(f"**@{t}@** has the deepest dip of the list, {r(t).depth/1e4:.1f}%." if r(t).depth==T.depth.max() else f"**@{t}@** has a dip of {r(t).depth/1e4:.1f}%.")+f" The dips of its {int(t5.nt[t])} TESS sectors agree. Gaia sees 1.21 ± 0.08 of the expected depth and ZTF red 0.82 ± 0.07, which is 3.7σ apart. Test 5 allows for 10% of scatter between instruments, and with it the two agree."+(f" It also has the largest margin against a hidden pair, Δχ² of {HP[t]:.0f}." if HP[t]==max(HP[x] for x in O) else '')
    t=274554557
    if t in T.index: o[t]=f"**@{t}@** comes from the second search too, from sector 50. Its first odds were only 71%. With {int(t5.nt[t])} TESS sectors they rose to {100*g['M'].ODDS[t][0]/100:.0f}%, but its cautious odds stay close to the bar. The star gives {100*ST.sh.c15[t]:.0f}% of the light in its TESS pixels, and Gaia and ZTF show the dip on it at {t5.onstar[t]:.0f}σ. The mass limit, {r(t).lim3:.0f} Jupiter masses, does not exclude a very small star."
    t=399625094
    if t in T.index and t in W: o[t]=f"**@{t}@** is weak. {wp(t)}"
    t=294212560
    if t in T.index: fr=1/(1+10**(.4*(19.1049-15.5167))); need=r(t).depth/1e6/fr; o[t]=f"**@{t}@** has a neighbor 0.43 arcseconds away that is 3.6 magnitudes fainter. That star gives {100*fr:.1f}% of the light of the pair, so it would have to lose {100*need:.0f}% of its own light to cause the dip. A pair of ordinary stars can lose half at most. Gaia DR4 gives no RUWE here, and the value of the third data release, 1.596, lies just below our limit of 1.6. A sharp image should come first for this star."
    t=126456934
    if t in T.index: o[t]=f"**@{t}@** has a neighbor 3.8 arcseconds away at the same distance and with the same motion, so the two stars probably form a wide pair. The neighbor is 2.8 magnitudes fainter, and the AAVSO index lists it as a rotating star with a period of 0.385 days. Gaia measures the two stars apart and sees the dip on the brighter one, with 0.85 ± 0.15 of the expected depth."
    t,u=302900620,287136922
    if t in T.index and u in T.index: o[t]=f"**@{u}@ and @{t}@** would be very large planets, with {r(u).Rp:.2f} ± {r(u).eRp:.2f} and {r(t).Rp:.2f} ± {r(t).eRp:.2f} Jupiter radii. The second lies right at the limit of our size test. The NASA Exoplanet Archive lists only seven transiting planets of 2 Jupiter radii or more. Both would be hot, {r(u).Teq:,.0f} and {r(t).Teq:,.0f} K, and hot planets tend to be large."
    t=419918539
    if t in T.index: o[t]=f"**@{t}@** is the smallest candidate here, with {r(t).Rp:.2f} ± {r(t).eRp:.2f} Jupiter radii, and it circles a small, cool star ({r(t).Teff:,.0f} K, {r(t).Ms:.2f} solar masses). Its margin against a hidden pair, Δχ² of {HP[t]:.1f}, is only just above our limit of 9."
    t=66272083
    if t in T.index and t in W: o[t]=f"**@{t}@** is weak. {wp(t)}"
    t=373878027
    if t in T.index and t in W: o[t]=f"**@{t}@** is weak. {wp(t)}"
    t=20431105
    if t in T.index: o[t]=f"**@{t}@** owes its place to the Gaia spectra. From its tides alone the odds would be 61% and 37%. The spectra give {f'{r(t).Mv:.0f}'.replace('-','−')} ± {r(t).eMv:.0f} Jupiter masses, {abs(r(t).Mv/r(t).eMv):.1f}σ on the wrong side of zero. That is noise, but it speaks against a heavy companion. One Gaia visit near the middle of the dip found the star 4.2% fainter, where the dip should be 2.5% deep. So Gaia's depth comes out at 1.57 ± 0.19 of the expected one, 3σ too deep, while ZTF red sees 0.94 ± 0.15."+(f" It is also weak. {wp(t)}" if t in W else '')
    t=416046185
    if t in T.index: o[t]=f"**@{t}@** may be very large too, with {r(t).Rp:.2f} ± {r(t).eRp:.2f} Jupiter radii. The wide error comes from its star, {r(t).Rs:.1f} ± {r(t).eRs:.1f} solar radii."
    t=288469671
    if t in T.index: o[t]=f"**@{t}@** comes from the second search. It has data from {int(t5.nt[t])} TESS sectors{', the most of the list,' if t5.nt[t]==max(t5.nt[x] for x in O) else ''} and its cautious odds, {g['M'].ODDS[t][1]:.0f}%, are just above the bar."+(f" It is weak as well. {wp(t)}" if t in W else '')
    t=445380870
    if t in T.index and t in W: o[t]=f"**@{t}@** is weak. {wp(t)}"
    t=297681001
    k=[t for t in (120258455,385342398) if t in T.index]
    if k: o['a']=f"{g['lst'](sorted(k,key=g['M'].NUM.get))} {'are' if len(k)>1 else 'is'} among the 872,720 stars that [Kostov et al. (2025)]({AX}2506.05631) list for dips that a neural network flagged, without a period or further checks."
    if 275042176 in T.index and 368273285 in T.index and 373878027 in T.index: o['b']="From Gaia data the AAVSO index of variable stars lists @275042176@, @368273285@ and @373878027@ as rotating stars, with periods of 14.9, 16.5 and 3.24 days. The dips do not follow these periods. It lists @8497491@ and @316243777@ as rotating stars and @416046185@ as a pulsating star, all without a period."
    lo=sorted([t for t in T.index if t5.onstar[t]<5.6],key=g['M'].NUM.get)
    if lo: o['c']=f"For {g['lst'](lo)} the proof of place is thin: Gaia and ZTF show the dip on the star at {min(t5.onstar[t] for t in lo):.1f} to {max(t5.onstar[t] for t in lo):.1f}σ, just above our limit of 5σ. The TESS images put the lost light within {max(D2.off[t] for t in lo):.1f} arcseconds of these stars."
    return o
def pass2text(g):
    return 'later'
SETASIDE=[(357868357,2.34869,'Open','With the final masses its odds are 99% and 75%. But they rest on Gaia spectra that give a motion of the wrong sign, at 3.4σ. From the tides alone the odds are 93% and 42%.'),(259413165,1.76850,'Rejected','Two similar stars fit the dips and the Gaia spectra better than one.'),(312554295,2.10530,'Rejected','Two similar stars fit the dips and the Gaia spectra better than one.'),(26521967,3.50710,'Published','On the list of Tous (2026). Gaia and ZTF show the dip on the star at 4.8σ, just below our limit of 5σ.'),(440768655,4.10860,'Published','Tous (2026) posted it first, on December 27, 2026. It passes all our tests, with final odds of 96% and 91%.'),(121528789,2.35809,'Rejected','With all TESS data almost no dip is left.'),(137607145,2.80850,'Open','It passes all tests with odds of 91%, but its cautious odds are 63%.'),(328999970,3.64856,'Published','From the second search. Star Discovery AI (2026) lists it as an eclipsing binary. It passes our tests.'),(219825450,1.200162,'Open','From the second search. Gaia DR4 gives no RUWE for this star, and the third data release has no single-star fit, so it counts as a close double star.'),(445870605,5.08775,'Open','From the second search. It passes all tests, but its odds are 84% and 66%.'),(219487451,5.725673,'Rejected','From the second search. The size of the planet is uncertain by 16%, and two similar stars fit better than one.'),(258875503,1.801133,'Rejected','From the second search. The companion has 2.1 Jupiter radii, and two similar stars fit better than one.'),(393926229,8.590243,'Rejected','From the second search. Gaia and ZTF do not show the dip on the star, and the companion has 2.3 Jupiter radii.'),(139115888,1.74507,'Rejected','From the second search. The companion has 2.2 Jupiter radii. The star is on the list of Knowles (2026).')]

SECOND=('np17','np27','np33','np36','np37')      # batches of the second search
def reason(t,X,odds,second):
    f=X.FAIL.get(t,'') if t in X.index else ''; f='' if f!=f else f; k=f.split(',') if f else []; r=X.loc[t] if t in X.index else None; o=[]
    if 'twin' in k: o.append('two similar stars fit the dips and the Gaia spectra better than one')
    if 'size>2' in k: o.append(f'the companion would have {r.Rp:.1f} Jupiter radii')
    if 'on-star' in k: o.append('Gaia and ZTF do not show the dip on the star' if not r.onstar>=3 else f'Gaia and ZTF show the dip on the star at {r.onstar:.1f}σ only')
    if 'size error' in k and 'on-star' not in k: o.append(f'the size of the planet is uncertain by {100*r.relk:.0f}%')
    if 'shape' in k: o.append('the shape of the dip does not fit a star of the density that Gaia gives')
    if 'color' in k: o.append('the depth is not the same in every color')
    if 'alternate' in k: o.append('alternate dips differ')
    if 'second' in k: o.append('there is a second eclipse')
    if o: x=o[0] if len(o)==1 else ', '.join(o[:-1])+' and '+o[-1]; return ('Rejected' if set(k)&{'twin','size>2','alternate','second','shape'} else 'Open'),x[0].upper()+x[1:]+'.'
    if t in odds.index: return 'Open',f'It passes all tests, but its final odds are {100*odds.planet[t]:.0f}% and {100*odds.cautious[t]:.0f}%.'
    return None
def setaside(g):
    """rows of the appendix: hand-written ones first, the rest from the tests"""
    hand={r[0]:r for r in SETASIDE}; O=g['O']; NR=g['NR']; X=pd.read_csv('/home/claude/v6s/tests6.csv').drop_duplicates('tic',keep='last').set_index('tic'); od=pd.read_csv('/home/claude/p7/odds_all.csv').set_index('tic'); rows=[]
    for r in NR[(NR.fate!='candidate')&(NR.fate!='left out')&((NR['first']>=89.5)|(NR.odds>=89.5))].itertuples():
        t=int(r.tic)
        if t in hand: rows.append(hand[t]); continue
        if r.fate=='RUWE': from near7 import RUWE3; rows.append((t,r.P,'Open',f"Its RUWE in Gaia's third data release is {RUWE3[t]:.1f}, so it counts as a close double star.")); continue
        q=reason(t,X,od,False)
        if q: rows.append((t,r.P,)+q)
    done={x[0] for x in rows}; sec=[t for t in hand if t not in done and 'second search' in hand[t][3]]+[int(t) for t in X.index if X.base[t] in SECOND and int(t) not in O and int(t) not in hand and int(t) not in set(NR.tic)]
    for t in sec:
        if t in hand: rows.append(hand[t]); continue
        q=reason(t,X,od,True)
        if q: rows.append((t,float(pd.read_csv(f'/home/claude/{X.base[t]}/work/final3.csv').drop_duplicates('tic',keep='last').set_index('tic').P[t]),q[0],'From the second search. '+q[1]))
    miss=[t for t in hand if t not in {x[0] for x in rows}]; assert not miss,miss
    return rows
