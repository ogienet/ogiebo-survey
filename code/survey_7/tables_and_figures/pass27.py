"""the second search: pass2rows.txt (numbers per field, copied from the laptop), ss*.txt (signals that passed the automatic round) with the lookups ss*.out, pass2odds.txt (odds); recover.txt (visits of our own candidates)"""
import json,re,os,glob,pandas as pd,numpy as np
D='/home/claude/p7/'; S='/home/claude/s7/'; KN='https://doi.org/10.5281/zenodo.25672450'; LAS='https://arxiv.org/abs/2610.28518'; SDAI='https://doi.org/10.5281/zenodo.25315937'; EMO='https://doi.org/10.5281/zenodo.24886983'
REP=pd.read_csv('/home/claude/night/repo/published_signals.csv',dtype=str,keep_default_na=False).drop_duplicates('tic').set_index('tic')
NEWPUB={285004850:('dhillonv10 2026','https://skydex.org/tic-285004850-01','SkyDex, December 17, 2026'),229715396:('dhillonv10 2026','https://skydex.org/tic-229715396-01','SkyDex, December 18, 2026'),72765965:('dhillonv10 2026','https://skydex.org/tic-72765965-01','SkyDex, December 17, 2026; Star Discovery AI 2026 lists it as an eclipsing binary'),207424955:('Lastovka et al. 2026',LAS,''),161663730:('dhillonv10 2026','https://skydex.org/tic-161663730-01','SkyDex, December 17, 2026'),
 199548414:('Lastovka et al. 2026',LAS,''),229577239:('Crockett 2026','https://doi.org/10.5281/zenodo.23934729','called likely not a planet'),328999970:('Star Discovery AI 2026',SDAI,'listed as an eclipsing binary'),
 162518737:('Aggarwal 2026','https://doi.org/10.5281/zenodo.24440416','listed as an eclipsing binary'),8770642:('Kostov et al. 2025','https://arxiv.org/abs/2506.05631','listed as an eclipsing binary'),274271066:('Kostov et al. 2025','https://arxiv.org/abs/2506.05631','listed as an eclipsing binary'),229737478:('Kostov et al. 2025','https://arxiv.org/abs/2506.05631','listed as an eclipsing binary'),
 219799534:('Lastovka et al. 2026',LAS,'listed as a false positive'),158497794:('Lastovka et al. 2026',LAS,'listed as a false positive'),334753721:('Lastovka et al. 2026',LAS,'listed as a false positive'),411234285:('Lafarga et al. 2026 (RAVEN)','https://arxiv.org/abs/2603.22597','raw signal of an automatic search'),202504345:('Montes 2026 (EMONT)',EMO,'listed as an eclipsing binary, by Lastovka et al. 2026 as a false positive'),236985946:('Montes 2026 (EMONT)',EMO,'listed as an eclipsing binary'),48193941:('Montes 2026 (EMONT)',EMO,'listed as an eclipsing binary'),18067025:('Kunimoto et al. 2022 (TESS faint star search)','https://arxiv.org/abs/2112.02176','period 5.330 days, three times ours'),366698929:('Lafarga et al. 2026 (RAVEN)','https://arxiv.org/abs/2603.22597','period 4.558 days, three times ours')}
EARLIER=set().union(*[set(pd.read_csv(f).tic) for f in glob.glob('/home/claude/night/repo/data_release_[3-6]/signals_*.csv')]) | set(pd.read_csv('/home/claude/night/repo/signals_set_aside.csv').tic)
DR1=pd.concat([pd.read_csv('/home/claude/night/repo/data_release_1/all_stars_checked.csv',usecols=['tic','period_d']),pd.read_csv('/home/claude/night/repo/data_release_3/stars_checked_in_the_other_seven_fields.csv',usecols=['tic','period_d'])]).drop_duplicates('tic').set_index('tic').period_d      # stars that the first survey had checked and dropped
def seen(t,P):
    if t not in DR1.index: return False
    q=P/float(DR1[t]); q=q if q>=1 else 1/q; return abs(q/round(q)-1)<1e-3 and round(q)<=6
def signals():
    """one row per star of the second search that passed the automatic round"""
    import mk5 as M
    L={}; out={}
    for f in sorted(glob.glob(S+'ss[0-9].txt')):
        for l in open(f):
            v=l.split()
            if v: L.setdefault(int(v[0]),v)
    for f in sorted(glob.glob(S+'ss[0-9].out')):
        for l in open(f):
            m=re.match(r'^(FREE)?\s*(\d+) ',l)
            if m: out[int(m[2])]=(bool(m[1]),l)
    od={int(a.split(':')[0]):a.split(':')[1].split('/') for a in open(D+'pass2odds.txt').read().split()}; near=pd.read_csv(D+'near7.csv').set_index('tic'); cand=pd.read_csv('/home/claude/night/repo/candidates.csv').set_index('tic'); R=[]
    for t,v in L.items():
        fr,l=out[t]; st=re.search(r'\| (nothing known|candidate|false positive|star listed, other period|raw only) (\[.*?\]) \|',l); own=re.search(r'\| own (.*?) \|',l)[1]; kn='Knowles' in l; k=str(t); note=''
        if t in M.NAME: r,note=M.NAME[t],''
        elif t in cand.index: r,note='found again',cand.loc[t,'name']+(', on the list of Knowles 2026 too' if kn else '')
        elif t in NEWPUB: r,note='published',NEWPUB[t][0]+(', '+NEWPUB[t][2] if NEWPUB[t][2] else '')
        elif k in REP.index: r,note='published',REP.published_by[k]+(', '+REP.note[k] if REP.note[k] else '')
        elif kn: r,note='published','Knowles 2026'
        elif st and st[1] in('candidate','false positive'): r,note='published','; '.join(dict.fromkeys(re.findall(r"'([^']+?) (?:PC|TCE|FP|NFP|eclipsin|binaries|pipeline|planet|\(|BLS|vetted|sign|confirme)",st[2])))[:80]
        elif 'signals_' in own or own.strip() or t in EARLIER: r,note='found again','in the tables of our earlier parts'
        elif fr: r,note='new',('dropped in the first survey, see Data Release 1 or 3' if seen(t,float(v[4])) else '')
        else: r,note='star listed with another period',''
        o=od.get(t,('','')); R.append(dict(tic=t,field='sector '+v[6].split('-')[0]+' camera '+v[6].split('-')[1],ra_deg=v[1],dec_deg=v[2],tess_mag=v[3],period_d=v[4],first_radius_rjup=v[7],passed_every_test='yes' if v[5]=='p' else 'all but the proof of place',planet_odds_pct=min(99.9,float(o[0])) if o[0] else '',planet_odds_cautious_pct=min(99.9,float(o[1])) if o[1] else '',result=r,note=note))
    return pd.DataFrame(R)
ONLINE=set()
for f in sorted(glob.glob(S+'ss[0-9].out')):
    for l in open(f):
        m=re.search(r'Knowles list: TIC (\d+) \| data_release_',l)
        if m: ONLINE.add(int(m[1]))
def fields():
    R=[]
    for l in open(D+'pass2rows.txt'):
        if not l.strip(): continue
        x=json.loads(l); q=lambda k,i:(x[k] or [0,0,0,0])[i]; s,c=x['f'].split('-'); R.append(dict(field=f'sector {s} camera {c}',tess_magnitudes='13.3 to 15.4' if int(s) in (48,49) else '13.3 to 16.5',light_curves_searched=x['lc'],signals=q('S',0)+q('L',0)+q('GS',0)+q('GL',0),on_our_list_of_known_ones=q('S',1)+q('L',1)+q('GS',1)+q('GL',1),judged_in_earlier_searches=q('S',2)+q('L',2)+q('GS',2)+q('GL',2),passed_every_test=x['pass'],passed_all_but_the_proof_of_place=x['unp']))
    return pd.DataFrame(R)
FULL=[328999970,139115888,219487451,445870605,258875503,393926229,274554557]      # second search: stars with the full tests
def build(g,rows=None):
    num,lst,cap,word,N,PASS,M,T=(g[k] for k in 'num lst cap word N PASS M T'.split()); X=pd.read_csv('/home/claude/v6s/tests6.csv').drop_duplicates('tic',keep='last').set_index('tic'); F=fields(); Q=signals(); new=Q[(Q.result=='new')|Q.tic.isin(M.ORDER)]; pub=Q[Q.result=='published']; old=Q[Q.result=='found again']; cd=old[old.note.str.startswith('Ogiebo')]
    from extra7 import SECOND; full=[t for t in FULL if t in X.index or t in (328999970,139115888)]; nr_=set(pd.read_csv('/home/claude/p7/near7.csv').tic); full+=[int(t) for t in X.index if X.base[t] in SECOND and int(t) not in full and int(t) not in nr_]; bad=lambda t:(t==139115888) or (t in X.index and isinstance(X.FAIL[t],str) and X.FAIL[t]!='' and X.FAIL[t]==X.FAIL[t]); okf=[t for t in full if not bad(t)]
    rv=[l.split() for l in open(D+'recover.txt')] if os.path.exists(D+'recover.txt') else []; V=len(rv); hit=sum(r[2]=='1' for r in rv); cut=sum(r[3]=='1' for r in rv); nf=[t for t in full if t in set(new.tic)]; o_=dict(nfull=len(nf),nfull_ok=len([t for t in nf if t in okf]),new=len(new),full=len(full),full_ok=len(okf),n=len(Q))
    SEC=sorted({int(x.split()[1]) for x in F.field}); o_.update(sec=SEC,nf=len(F))
    lc=int(F.light_curves_searched.sum()); a49=F[F.field.str.contains('sector 4[89]')]
    ot_=Q[Q.result=='star listed with another period']; assert len(ot_)==1 and len(old)+len(pub)+len(new)+len(ot_)==len(Q); other_=f'one star is listed with another period (TIC {ot_.tic.iloc[0]})'; sn_=int(new.note.str.contains('first survey').sum())
    def text(g):
        s=(f"In its first round the survey searched each field in one TESS sector only. A planet that hides in the noise of one sector can show in another. So we have begun a second round with later sectors. It uses the same light curves and rules, and so far it covers {num(len(F))} camera fields of sectors {SEC[0]} to {SEC[-1]}. In sectors 48 and 49 we took the sample of the first round, stars of TESS magnitude 13.3 to 15.4 with a Gaia color BP−RP between 0.35 and 2.6. In the other sectors we went down to magnitude 16.5. A few brighter stars with known signals are always searched too. We searched {lc:,} light curves for years of 0.45 to 10 days and found {int(F.signals.sum()):,} signals, of which {int(F.on_our_list_of_known_ones.sum())} were on our lists of known ones. After the automatic round signals of {len(Q)} stars pass every test, or all but the proof of their place. We had {len(old)} of them before, among them {len(cd)} of our candidates. Others have published {len(pub)} (Section 7), and {other_}. That leaves {len(new)} signals. The first survey had seen {num(sn_)} of these too and dropped them in its cuts or in its check with Gaia. The other {len(new)-sn_} are new to us. We estimated the odds of all {len(new)} wherever Gaia and ZTF allow a dip on the star. ")
        nb=[t for t in full if t in set(new.tic)]; pa,pb=(dict(zip(new.tic,pd.to_numeric(new[c],errors='coerce'))) for c in ('planet_odds_pct','planet_odds_cautious_pct')); near_=[t for t in new.tic if pa[t]>=60 and pb[t]>=35]; print('near the bar, no full tests:',[t for t in near_ if t not in nb],'| full tests, below the limit:',[(t,pa.get(t),pb.get(t)) for t in nb if t not in near_]); s+=f"{cap(num(len(nb)))} of them had the full tests, all with first odds of at least 60% and cautious odds of at least 35%. A close double star with such odds was left out (TIC 219825450). "
        s+=f"{cap(num(len([t for t in nb if t in okf])))} passed, and "+(f"one of them reaches the bar with the final odds: {lst(PASS)}. " if len(PASS)==1 else f"{num(len(PASS))} reach the bar with the final odds: {lst(PASS)}. " if PASS else "none reaches the bar with the final odds. ")+"The others are in the Appendix, with two published signals that also had the full tests. "
        if V: s+=f"\n\n**How much one sector shows.** These fields hold our earlier 120 candidates {V} times, counting a star again in each sector. The search finds the right period in {hit} of the {V} cases, and {cut} of the signals pass the light-curve cuts. So one sector is enough to find the period of most of our candidates, but about a third are lost to cuts that keep out false alarms. A second round can bring them back."
        return s
    def credits(g):
        kn=sorted(int(t) for t in pub[pub.note.str.startswith('Knowles 2026')].tic); c="The second search also found signals that others have reported. The credit belongs to these authors.\n\n"
        dh=[t for t in (72765965,161663730,229715396,285004850) if t in set(Q.tic)]
        if dh: c+=f"- {'TIC '+', '.join(map(str,dh[:-1]))+' and '+str(dh[-1])} are candidates that dhillonv10 posted on SkyDex on December 17 and 18, 2026.\n"
        if kn: c+=f"- TIC {', '.join(map(str,kn[:-1]))+' and '+str(kn[-1]) if len(kn)>1 else kn[0]} {'are' if len(kn)>1 else 'is'} on the list that Knowles (2026) posted on December 26, 2026.\n"
        early=[t for t in kn if t in ONLINE]
        if early: c=c.rstrip('\n')+f" {cap(num(len(early)))} of these were already in the tables of our earlier data releases, as open signals: TIC {', '.join(map(str,early[:-1]))+' and '+str(early[-1]) if len(early)>1 else early[0]}.\n"
        if 199548414 in set(Q.tic): c+=f"- TIC 199548414 (5.9887 days) is a candidate of [Lastovka et al. (2026)]({LAS}) and of the LessWrong post of [jonathanbreitg (2026)](https://www.lesswrong.com/posts/kdybMpcFJ5iwCDJsd/how-i-discovered-an-exoplanet-and-the-science-apocalypse).\n"
        if 328999970 in set(Q.tic): c+=f"- TIC 328999970 (3.6486 days) passes all our tests, with first odds of 95% and 81%. The [Star Discovery AI (2026)]({SDAI}) catalog lists the signal as an eclipsing binary, so we do not count it.\n"
        n0=len(pub)-len(dh)-len(kn)-sum(t in set(Q.tic) for t in (199548414,328999970)); c+=f"- The other {n0} published signals of the second search are named in Data Release 7, with their authors. Most are candidates of Lastovka et al. (2026), or eclipsing binaries of [Kostov et al. (2025)](https://arxiv.org/abs/2506.05631) and other lists."
        return c
    o_.update(text=text,credits=credits,refs=[f'Kostov, V. B., et al. 2025, TESS Ten Thousand catalog of eclipsing binaries, ApJS, 279, 50. [arXiv:2506.05631](https://arxiv.org/abs/2506.05631)',f'Lastovka, M., et al. 2026, transit search in the ULTRASAT fields. [arXiv:2610.28518]({LAS})','jonathanbreitg 2026, How I discovered an Exoplanet & the science apocalypse. LessWrong, October 20. [lesswrong.com/posts/kdybMpcFJ5iwCDJsd](https://www.lesswrong.com/posts/kdybMpcFJ5iwCDJsd/how-i-discovered-an-exoplanet-and-the-science-apocalypse)',f'Star Discovery AI 2026, Star Discovery catalogue. Zenodo, [doi:10.5281/zenodo.25315937]({SDAI})']); return o_
if __name__=='__main__':
    Q=signals(); print(len(Q),Q.result.str.replace(r'Ogiebo-\d+','candidate',regex=True).value_counts().to_dict()); print(Q[Q.result.isin(['published'])][['tic','note']].to_string()); F=fields(); print(F.to_string()); print(F.select_dtypes('number').sum())
