# Data Release 4, the lists: 102 signals with their odds, the published signals found again, the signals set aside
import sys, pandas as pd, numpy as np; sys.path.insert(0,'/home/claude/s4'); import mk4 as M
O='/home/claude/s4/dr4/'; q=pd.read_csv(O+'raw102.txt',header=None,names='tic set field ra_deg dec_deg tess_mag period_d mid_dip_btjd depth_pct radius_rjup_first_estimate planet_odds_pct planet_odds_cautious_pct'.split(),dtype={'field':str}); assert len(q)==102
ASIDE={13389037:'open: noisy Gaia spectra fit two similar stars slightly better than one',189907694:'open: size uncertain by 28%',289970536:'open: nearly grazing, size uncertain by 20%',336389250:'open: hint of a second eclipse, hidden star not excluded',155873841:'rejected: two equal stars that circle each other in 1.2802 days'}
def outcome(r):
    if r.tic in M.NUM: return 'candidate, '+('weak' if r.tic in M.W else 'solid')
    if r.tic in ASIDE: return ASIDE[r.tic]
    o=round(r.planet_odds_pct); return 'open: good odds, but low cautious odds' if o>=80 else 'open: unclear' if o>=20 else 'planet odds below 20%'
q['outcome']=[outcome(r) for r in q.itertuples()]; q.insert(0,'name',[M.NAME.get(t,'') for t in q.tic]); q['found_by']=q['set'].map({'S':'new fields, years of 0.45 to 2.2 days','L':'new fields, years of 2.2 to 10 days','2':'second look at the earlier fields'}); q['first_seen_in']=['sector %s camera %s'%tuple(f.split('.')) for f in q.field]
q['_n']=[M.NUM.get(t,999) for t in q.tic]; q=q.sort_values(['_n','planet_odds_pct'],ascending=[True,False]).drop(columns=['_n','set','field']); q.to_csv(O+'signals_102.csv',index=False); print(q.outcome.str.split(':').str[0].value_counts().to_string()); print(q.outcome.value_counts().to_string())
P={}
import glob
for f in glob.glob('/home/claude/newpass/*.txt'):
    for l in open(f):
        w=l.split()
        if len(w)>5 and w[0].isdigit():
            try: P.setdefault(int(w[0]),float(w[1]))
            except ValueError: pass
P[309964948]=3.4163; P[198556042]=4.362136; P[158563959]=6.473799; P[274809983]=1.7634; P[453353493]=5.46757
LA='Lastovka et al. 2026, arXiv:2610.28518'; LW='jonathanbreitg 2026, LessWrong, https://www.lesswrong.com/posts/kdybMpcFJ5iwCDJsd/how-i-discovered-an-exoplanet-and-the-science-apocalypse'
R=[(t,LA) for t in (158563959,160551250,160601892,198178835,198187999,198355020,198356466,198381906,198392766,198556042,207501179,219775604,219789029,219799142,219854818,230135119,233008520,233198793,236763819,237096618,237100982,287151358,356735570,376847407)]+[(288133137,'Benoit 2026, doi:10.5281/zenodo.24151900'),(401320412,'Benoit 2026, doi:10.5281/zenodo.24342152'),(21015230,'Benoit 2026, doi:10.5281/zenodo.24620999')]+[(t,LW) for t in (165311940,224608257,258509677)]+[(t,f'dhillonv10 2026, https://skydex.org/tic-{t}-01') for t in (274809983,309964948,459868484)]+[(467362681,'Gaia Collaboration 2026, arXiv:2612.15775'),(453353493,'Brzozowiec 2026, doi:10.5281/zenodo.25285736')]
NOTE={158563959:'their table gives 6.0000 days; the same dips return every 6.4738 days in our data',198556042:'their table gives 4.0000 days and a false-positive probability of 1; the same dips return every 4.3621 days in our data',224608257:'also in the table of Lastovka et al. 2026, with a period of 7.0000 days',356735570:'also in the LessWrong post of jonathanbreitg',219775604:'also found by the first three surveys; Kostov et al. 2025 list it as an eclipsing binary',287151358:'also found by the first three surveys; Kostov et al. 2025 list it as an eclipsing binary',219854818:'Kostov et al. 2025 list it as an eclipsing binary',237100982:'Kostov et al. 2025 list it as an eclipsing binary',288133137:'Kostov et al. 2025 list it as an eclipsing binary',309964948:'the first three surveys met it at a third of its period',453353493:'passes all eight tests'}
D=pd.DataFrame([dict(tic=t,period_d=P.get(t,np.nan),reported_by=r,note=NOTE.get(t,'')) for t,r in R]); assert len(D)==35 and D.tic.is_unique; print(D[D.period_d.isna()].tic.tolist(),'without a period'); D.to_csv(O+'published_signals_found_again.csv',index=False); print(D.head(30).to_string())
