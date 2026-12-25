# files for the note of December 23, 2026: the two extra camera fields, in the same form as the main data package
import sys, os; sys.path.insert(0,'/home/claude/v2'); import numpy as np, pandas as pd, pickle
O='/home/claude/v3/added/'; W='/home/claude/last2/work/'; NAME={280787413:'Ogiebo-39',103297660:'Ogiebo-40'}
C1='No dip on this star in Gaia, or data unclear'; C2='Known binary, blended or poorly fitted star'; C3='Too deep or too large for a planet'; C4='Dip not proven to be on this star'; C5='Dip shape does not fit a planet'; C6='Depth changes with color'; C7='Alternate dips differ, or a second eclipse'; C8='Size not pinned down'; C9='Two similar stars, or too heavy'; C11='Passed every test, and new'
# 1 fate of each unlisted signal (first failed test counts), same rules as the main search
B=pd.read_csv(W+'stageB.csv').drop_duplicates('tic').set_index('tic'); F=pd.read_csv(W+'finalists.csv').drop_duplicates('tic').set_index('tic'); g=pd.read_csv(W+'gclass.csv').drop_duplicates('tic').set_index('tic').gclass; Q=pd.read_csv(W+'judgedB.csv').drop_duplicates('tic').set_index('tic'); Q['bad']=Q.bad.fillna(''); fate={}
for t in B.index:
    if t in NAME: k=C11
    elif t in Q.index:
        x=Q.loc[t].bad.split('; ')[0]; k={'1':C2,'2':C4,'3':C5,'4':C3,'5':C6,'6':C7,'7':C7,'8':C9}[x[0]] if x else C3
    elif g.get(t) in ('off-star','variable'): k=C1
    elif g.get(t)=='stellar eclipse': k=C3
    elif t in F.index: f=F.loc[t]; k=C2 if (f.ruwe>1.6 or pd.notna(f.nss) or pd.notna(f.efreq) or pd.isna(f.plx)) else C3
    else: k='no Gaia row'
    fate[t]=k
print(pd.Series(fate).value_counts().to_string())
A=pd.read_csv(W+'stageA_flag.csv').drop_duplicates('tic').set_index('tic'); q=A.loc[list(fate)]
U=pd.DataFrame(dict(tic=list(fate),ra_deg=q.ra.round(5).values,dec_deg=q.dec.round(5).values,tess_mag=q['T'].round(2).values,period_d=q.P.round(6).values,epoch_btjd=q.t0.round(4).values,depth_ppm=(1e6*q.depth).round(-1).values,part='sector 25 camera 3 and sector 26 camera 4',first_failed_test_or_result=list(fate.values()))).sort_values('tic'); U.to_csv(O+'all_unlisted_signals.csv',index=False)
# 2 every star that the first cuts flagged and that was not flagged before
def cuts(r,strict):
    q=[]; d=r.depth; L,f=(3.5,0.1) if strict else (6,0.15)
    if not r.snr>10: q.append('combined signal too weak')
    if r.nsec_bad>0: q.append('dip missing in a sector')
    if not (r.oe_sig<L or abs(r.odd-r.even)<f*d): q.append('alternate dips differ')
    if not (r.sec05<4*r.esec or r.sec05<0.1*d): q.append('second eclipse')
    if not d>0.002: q.append('too shallow')
    if not d<0.05: q.append('too deep')
    if not (abs(r.c2)<0.06*d or abs(r.c2)<3*r.ec2): q.append('strong variation outside the dip')
    if not r.dur*24<4: q.append('lasts too long')
    return q
P=pd.read_csv(W+'pass1.csv').drop_duplicates('gaia').set_index('gaia'); one=pd.read_csv(W+'stageA_flag1.csv').drop_duplicates('gaia').set_index('gaia'); two=pd.read_csv(W+'stageA_flag.csv').drop_duplicates('gaia').set_index('gaia'); D=[]
for gg in P.index:
    if gg in two.index: r=two.loc[gg]; strict=False
    elif gg in one.index: r=one.loc[gg]; strict=True
    else: p=P.loc[gg]; D.append(dict(tic=0,gaia_dr3_source_id=gg,ra_deg=p.ra,dec_deg=p.dec,tess_mag=p['T'],period_d=p.P,depth=p.depth,sectors_with_dip=np.nan,sectors_measured=np.nan,on_input_list=0,result='not checked: no TIC number',detail='')); continue
    rep=r.nsec_ok>=2 or (gg in one.index and one.loc[gg].nsec_ok>=2)
    if bool(r.okA) and r.nsec_ok>=2: res,why=('already on a list of planets or candidates','') if r.known==1 else ('unlisted signal, tested with Gaia',fate.get(int(r.tic),''))
    elif rep: res='dip returned, dropped by the automatic cuts'; c=cuts(r,strict); why='; '.join(c) if c else 'dip in fewer than two sectors in the joint data'
    else: res,why='dip did not return in two sectors',''
    D.append(dict(tic=int(r.tic),gaia_dr3_source_id=gg,ra_deg=r.ra,dec_deg=r.dec,tess_mag=r['T'],period_d=r.P,depth=r.depth,sectors_with_dip=r.nsec_ok,sectors_measured=r.nsec,on_input_list=int(r.known),result=res,detail=why))
D=pd.DataFrame(D); D.insert(6,'depth_ppm',(1e6*D.depth).round(0)); D=D.drop(columns='depth').sort_values(['result','tic'])
for c,n in (('ra_deg',5),('dec_deg',5),('tess_mag',2),('period_d',6)): D[c]=D[c].round(n)
for c in ('sectors_with_dip','sectors_measured'): D[c]=D[c].astype('Int64')
D.to_csv(O+'all_stars_checked.csv',index=False); print(len(D)); print(D.result.value_counts().to_string())
# 3 transit times
t=pd.read_csv(W+'ttimes_new.csv'); t=t[t.tic.isin(NAME)].rename(columns=dict(e='error_d')); t.insert(0,'name',t.tic.map(NAME)); t['bjd_tdb']=(t['T']+2457000).round(5); t['error_d']=t.error_d.round(5); t[['name','tic','sector','epoch','bjd_tdb','error_d']].sort_values(['tic','sector']).to_csv(O+'transit_times.csv',index=False); NTT=t.groupby('tic').size().to_dict(); print('transit times',NTT)
# 4 single dips of the third check
d=pd.read_csv('/home/claude/skeptic3/data_g/events2.csv'); d=d.assign(name=d.tic.map(lambda x:NAME.get(int(x),'TIC %d'%x)))[['name','tic','sec','n','tc','A','e','fI','fL','fR','full']].rename(columns=dict(sec='sector',n='epoch_n',tc='mid_btjd',A='depth_pct',e='depth_err_pct',fI='dip_coverage',fL='before_coverage',fR='after_coverage',full='enough_clean_data')); d.round(4).to_csv(O+'single_dips.csv',index=False); print('single dips',d[d.enough_clean_data].groupby('name').size().to_dict())
