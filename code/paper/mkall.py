# every star the first pass flagged, and what became of its dip
import pandas as pd, numpy as np
R={'work':'sectors 20-23','belt/work':'sectors 42 and 46','east/work':'neighboring fields'}; H='/home/claude/'
def cuts(r,strict):
    q=[]; d=r.depth; L,f=(3.5,0.1) if strict else (6,0.15)
    if not r.snr>10: q.append('combined signal too weak')
    if r.nsec_bad>0: q.append('dip missing in a sector')
    if not (r.oe_sig<L or abs(r.odd-r.even)<f*d): q.append('alternate dips differ')
    if not (r.sec05<4*r.esec or r.sec05<0.1*d): q.append('second eclipse')
    k=r.d_aper/r.d_psf if strict else np.nan
    if strict and np.isfinite(k) and not (0.5<k<2): q.append('two flux measurements disagree')
    if not d>0.002: q.append('too shallow')
    if not d<0.05: q.append('too deep')
    if not (abs(r.c2)<0.06*d or abs(r.c2)<3*r.ec2): q.append('strong variation outside the dip')
    if not r.dur*24<4: q.append('lasts too long')
    return q
U=pd.read_csv(H+'pkg2/all_unlisted_signals.csv').set_index('tic').first_failed_test_or_result; best={}
for b,part in R.items():
    P=pd.read_csv(f'{H}{b}/pass1.csv').drop_duplicates('gaia').set_index('gaia'); one=pd.read_csv(f'{H}{b}/'+('stageA_flag.csv' if b=='work' else 'stageA_flag1.csv')).drop_duplicates('gaia').set_index('gaia'); two=pd.read_csv(f'{H}{b}/stageA_flag.csv').drop_duplicates('gaia').set_index('gaia')
    for g in set(P.index)|set(two.index):
        if g in two.index: r=two.loc[g]; strict=(b=='work')
        elif g in one.index: r=one.loc[g]; strict=True
        else: best.setdefault(g,(0,dict(tic=0,ra=P.loc[g].ra,dec=P.loc[g].dec,T=P.loc[g]['T'],P=P.loc[g].P,depth=P.loc[g].depth,nsec_ok=np.nan,nsec=np.nan,known=0,part=part,result='not checked: no TIC number',why=''))); continue
        rep=r.nsec_ok>=2 or (g in one.index and one.loc[g].nsec_ok>=2)
        if bool(r.okA) and r.nsec_ok>=2:
            if r.known==1: lv,res,why=3,'already on a list of planets or candidates',''
            else: lv,res,why=4,'unlisted signal, tested with Gaia',U.get(int(r.tic),'')
            if lv==4 and int(r.tic)==141765247: res,why='unlisted signal, no Gaia brightness data','Too deep: a V-shaped dip of 9% or more'
        elif rep: lv,res=2,'dip returned, dropped by the automatic cuts'; q=cuts(r,strict); why='; '.join(q) if q else 'dip in fewer than two sectors in the joint data'
        else: lv,res,why=1,'dip did not return in two sectors',''
        o=dict(tic=int(r.tic),ra=r.ra,dec=r.dec,T=r['T'],P=r.P,depth=r.depth,nsec_ok=r.nsec_ok,nsec=r.nsec,known=int(r.known),part=part,result=res,why=why)
        if g not in best or lv>best[g][0]: best[g]=(lv,o)
base=set().union(*[set(pd.read_csv(f'{H}{b}/pass1.csv').gaia) for b in R]); D=pd.DataFrame([dict(gaia_dr3_source_id=g,**o) for g,(l,o) in best.items() if g in base])
D=D.rename(columns=dict(ra='ra_deg',dec='dec_deg',T='tess_mag',P='period_d',nsec_ok='sectors_with_dip',nsec='sectors_measured',known='on_input_list',why='detail')); D['depth_ppm']=(D.depth*1e6).round(0); D=D[['tic','gaia_dr3_source_id','ra_deg','dec_deg','tess_mag','period_d','depth_ppm','sectors_with_dip','sectors_measured','on_input_list','part','result','detail']].sort_values(['result','tic'])
for c,n in (('ra_deg',5),('dec_deg',5),('tess_mag',2),('period_d',6)): D[c]=D[c].round(n)
for c in ('sectors_with_dip','sectors_measured'): D[c]=D[c].astype('Int64')
D.to_csv(H+'pkg2/all_stars_checked.csv',index=False); print(len(D)); print(D.result.value_counts().to_string()); q=D[D.result.str.startswith('dip returned')]; print(q.detail.str.split('; ').explode().value_counts().to_string()); print('first reason:',q.detail.str.split('; ').str[0].value_counts().to_dict()); u=D[D.result.str.startswith('unlisted')]; print(len(u),u.tic.nunique(),u.detail.value_counts(dropna=False).to_string())
