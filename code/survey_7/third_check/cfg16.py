import pandas as pd, numpy as np, json, os
O='/home/claude/skeptic3/data16/'
ORD=[165157353,393946979,289920797,156784318,400409254,103654754,257063503,252953399,10059391,406537067,137479581,459766716,252905402,14826370,155656686,233500698]
NAME={t:(f'Ogiebo-{i+1}' if i<14 else 'rescued') for i,t in enumerate(ORD)}
S1='/home/claude/skeptic/'; S2_='/home/claude/skeptic2/'
BASE={t:(S2_ if t==155656686 else S1) for t in ORD}
_i=dict(gaia_dr4='int64',tic='int64')
_T=pd.concat([pd.read_csv(S1+'targets_ref.csv',dtype=_i),pd.read_csv(S2_+'targets_ref.csv',dtype=_i).query('tic==155656686')])
_T={int(r.tic):r for r in _T.itertuples()}
_F=pd.concat([pd.read_csv('/home/claude/work/final3.csv'),pd.read_csv('/home/claude/belt/work/final3.csv')]).drop_duplicates('tic').set_index('tic')
TG={t:(_T[t].ra,_T[t].dec,int(_T[t].gaia_dr4)) for t in ORD}
EP={t:(float(_T[t].period_d),float(_T[t].epoch_btjd),float(_F.loc[t].T14h)) for t in ORD}
SH={t:(float(_F.loc[t].k),float(_F.loc[t].b),float(_F.loc[t].aR)) for t in ORD}
F3=_F
NB=pd.concat([pd.read_csv(S1+'gaia/neighbours.csv',dtype=dict(source_id='int64')),pd.read_csv(S2_+'gaia/neighbours.csv',dtype=dict(source_id='int64')).query('tic==155656686')],ignore_index=True); NB=NB[NB.tic.isin(ORD)].reset_index(drop=True)
if os.path.exists(O+'wide.csv'): NB=pd.concat([NB,pd.read_csv(O+'wide.csv',dtype=dict(source_id='int64'))],ignore_index=True)
SEC=json.load(open(S1+'out/sectors.json')); _s2=json.load(open(S2_+'out/sectors.json')); SEC['155656686']=_s2['155656686']
_A=pd.concat([pd.read_csv(S1+'gaia/tab_ap_xp.csv',dtype=dict(source_id='int64')),pd.read_csv(S2_+'gaia/tab_ap_xp.csv',dtype=dict(source_id='int64'))]).drop_duplicates('source_id'); AP={int(r.source_id):r for r in _A.itertuples()}
NOM={t:((AP[TG[t][2]].mass_flame if np.isfinite(AP[TG[t][2]].mass_flame) else AP[TG[t][2]].mass_gspphot),(AP[TG[t][2]].radius_flame if np.isfinite(AP[TG[t][2]].radius_flame) else AP[TG[t][2]].radius_gspphot)) for t in ORD}
GR=pd.DataFrame([NB[(NB.tic==t)&(NB.source_id==TG[t][2])].iloc[0] for t in ORD]).set_index('tic'); GR.index=GR.index.astype(int)
EBV={int(k):v for k,v in json.load(open(S1+'out/ebv.json')).items()}
if os.path.exists(O+'ebv_extra.json'): EBV.update({int(k):v for k,v in json.load(open(O+'ebv_extra.json')).items()})
O7='/home/claude/skeptic3/data/'
EP7={113955503:(1.675602,2804.35127,2.13),155011790:(2.146062,2815.31117,2.16),88776521:(2.155580,2857.50810,1.62),171426934:(1.808850,2762.92753,1.56),145752521:(1.735683,2613.55370,2.32),149395591:(2.113462,2578.01448,1.97),384880905:(1.842310,2880.98901,1.91)}
SH7={113955503:(.108,.2,6.6),155011790:(.104,.79,5.78),88776521:(.163,.63,9.4),171426934:(.168,.73,8.2),145752521:(.122,.1,6.5),149395591:(.168,.43,9.3),384880905:(.124,.55,6.6)}
if os.environ.get('SKSET')=='7':
    O='/home/claude/skeptic3/data7/'; ORD=list(EP7); EP=EP7; SH=SH7; NAME={t:'new' for t in ORD}; BASE={t:S2_ for t in ORD}
    _t2=pd.read_csv(S2_+'targets_ref.csv',dtype=_i); TG={int(r.tic):(r.ra,r.dec,int(r.gaia_dr4)) for r in _t2.itertuples() if int(r.tic) in ORD}
    NB=pd.read_csv(S2_+'gaia/neighbours.csv',dtype=dict(source_id='int64')); NB=NB[NB.tic.isin(ORD)].reset_index(drop=True)
    NOM={t:(AP[TG[t][2]].mass_flame,AP[TG[t][2]].radius_flame) for t in ORD}
    GR=pd.DataFrame([NB[(NB.tic==t)&(NB.source_id==TG[t][2])].iloc[0] for t in ORD]).set_index('tic'); GR.index=GR.index.astype(int)
    EBV={int(k):v for k,v in json.load(open(S2_+'out/ebv.json')).items()}
if os.environ.get('SKSET')=='e':
    O='/home/claude/skeptic3/data_e/'; ORD=[308025598,116246863,115967979,29289821,274928255,85461306,157365014]; BASE={t:S2_ for t in ORD}; NAME={t:'East' for t in ORD}; WKRV='/home/claude/east/work/'
    _t2=pd.read_csv(S2_+'targets_ref.csv',dtype=_i); _T={int(r.tic):r for r in _t2.itertuples() if int(r.tic) in ORD}; _F=pd.read_csv('/home/claude/east/work/final3.csv').drop_duplicates('tic',keep='last').set_index('tic'); F3=_F
    TG={t:(_T[t].ra,_T[t].dec,int(_T[t].gaia_dr4)) for t in ORD}; EP={t:(float(_T[t].period_d),float(_T[t].epoch_btjd),float(_F.loc[t].T14h)) for t in ORD}; SH={t:(float(_F.loc[t].k),float(_F.loc[t].b),float(_F.loc[t].aR)) for t in ORD}
    NB=pd.read_csv(S2_+'gaia/neighbours.csv',dtype=dict(source_id='int64')); NB=NB[NB.tic.isin(ORD)].reset_index(drop=True)
    if os.path.exists(O+'wide.csv'): NB=pd.concat([NB,pd.read_csv(O+'wide.csv',dtype=dict(source_id='int64'))],ignore_index=True)
    NB.loc[NB.source_id==1383960959533603328,'bp_rp']=2.1   # 1.18" companion of 29289821 has no Gaia colour; M dwarf colour from its absolute magnitude 8.9
    SEC=json.load(open(S2_+'out/sectors.json')); NOM={t:((AP[TG[t][2]].mass_flame if np.isfinite(AP[TG[t][2]].mass_flame) else AP[TG[t][2]].mass_gspphot),(AP[TG[t][2]].radius_flame if np.isfinite(AP[TG[t][2]].radius_flame) else AP[TG[t][2]].radius_gspphot)) for t in ORD}
    GR=pd.DataFrame([NB[(NB.tic==t)&(NB.source_id==TG[t][2])].iloc[0] for t in ORD]).set_index('tic'); GR.index=GR.index.astype(int)
    EBV={int(k):v for k,v in json.load(open(S2_+'out/ebv.json')).items()}
    if os.path.exists(O+'ebv_extra.json'): EBV.update({int(k):v for k,v in json.load(open(O+'ebv_extra.json')).items()})
if os.environ.get('SKSET')=='f':
    # batch 3: last eight stars; a star is taken only when the coordinator's files for it are complete
    O='/home/claude/skeptic3/data_f/'; _want=[5672515,73487492,201041230,129864050,76039948,186384634,388135363,236960962,440825607]; NAME={t:'B3' for t in _want}; BASE={t:S2_ for t in _want}
    _t2=pd.read_csv(S2_+'targets_ref.csv',dtype=_i).drop_duplicates('tic',keep='last'); _T={int(r.tic):r for r in _t2.itertuples() if int(r.tic) in _want}; _F=pd.concat([pd.read_csv('/home/claude/east/work/final3.csv'),pd.read_csv('/home/claude/belt/work/final3.csv').query('tic==440825607')]).drop_duplicates('tic',keep='last').set_index('tic'); F3=_F
    SEC=json.load(open(S2_+'out/sectors.json')); _nb=pd.read_csv(S2_+'gaia/neighbours.csv',dtype=dict(source_id='int64')); ORD=[t for t in _want if t in _F.index and t in _T and str(t) in SEC and (_nb.tic==t).any()]
    TG={t:(_T[t].ra,_T[t].dec,int(_T[t].gaia_dr4)) for t in ORD}; EP={t:(float(_T[t].period_d),float(_T[t].epoch_btjd),float(_F.loc[t].T14h)) for t in ORD}; SH={t:(float(_F.loc[t].k),float(_F.loc[t].b),float(_F.loc[t].aR)) for t in ORD}
    _e=pd.read_csv('/home/claude/east/work/ephem_all.csv').drop_duplicates('tic',keep='last').set_index('tic')
    if 388135363 in EP: EP[388135363]=(float(_e.loc[388135363].P),float(_e.loc[388135363].Tc),EP[388135363][2])   # coordinator's clock, as asked
    if os.path.exists(O+'ephem_own.csv'):   # clock refitted to the TESS dips of each sector (timing.py); the listed clock was 5 min off for 73487492 and drifting for 236960962
        for r in pd.read_csv(O+'ephem_own.csv').itertuples():
            if int(r.tic) in EP: EP[int(r.tic)]=(EP[int(r.tic)][0]+r.c1,EP[int(r.tic)][1]+r.c0,EP[int(r.tic)][2])
    NB=_nb[_nb.tic.isin(ORD)].reset_index(drop=True)
    if os.path.exists(O+'wide.csv'): NB=pd.concat([NB,pd.read_csv(O+'wide.csv',dtype=dict(source_id='int64'))],ignore_index=True)
    NB.loc[NB.source_id==327111959168950019,'bp_rp']=2.6   # 0.28" companion of 73487492 has no Gaia colour; colour from its absolute magnitude 10.9 (about 0.3 Msun)
    NOM={t:((AP[TG[t][2]].mass_flame if np.isfinite(AP[TG[t][2]].mass_flame) else AP[TG[t][2]].mass_gspphot),(AP[TG[t][2]].radius_flame if np.isfinite(AP[TG[t][2]].radius_flame) else AP[TG[t][2]].radius_gspphot)) for t in ORD}
    GR=pd.DataFrame([NB[(NB.tic==t)&(NB.source_id==TG[t][2])].iloc[0] for t in ORD]).set_index('tic'); GR.index=GR.index.astype(int)
    EBV={int(k):v for k,v in json.load(open(S2_+'out/ebv.json')).items()}
    if os.path.exists(O+'ebv_extra.json'): EBV.update({int(k):v for k,v in json.load(open(O+'ebv_extra.json')).items()})
    if os.environ.get('DUST')=='gaia': EBV={t:float(AP[TG[t][2]].ebpminrp_gspphot)/1.25 if hasattr(AP[TG[t][2]],'ebpminrp_gspphot') else EBV[t] for t in ORD}   # alternative: Gaia's own reddening
if os.environ.get('SKSET')=='g':
    # last two patches (Dec 23): three stars
    O='/home/claude/skeptic3/data_g/'; _want=[280787413,103297660,395524530]; NAME={t:'L2' for t in _want}; BASE={t:S2_ for t in _want}; WKRV='/home/claude/last2/work/'
    _t2=pd.read_csv(S2_+'targets_ref.csv',dtype=_i).drop_duplicates('tic',keep='last'); _T={int(r.tic):r for r in _t2.itertuples() if int(r.tic) in _want}; _F=pd.read_csv('/home/claude/last2/work/final3.csv').drop_duplicates('tic',keep='last').set_index('tic'); F3=_F
    SEC=json.load(open(S2_+'out/sectors.json')); _nb=pd.read_csv(S2_+'gaia/neighbours.csv',dtype=dict(source_id='int64')); ORD=[t for t in _want if t in _F.index and t in _T and str(t) in SEC and (_nb.tic==t).any()]
    TG={t:(_T[t].ra,_T[t].dec,int(_T[t].gaia_dr4)) for t in ORD}; EP={t:(float(_F.loc[t].P),float(_F.loc[t].T0),float(_F.loc[t].T14h)) for t in ORD}; SH={t:(float(_F.loc[t].k),float(_F.loc[t].b),float(_F.loc[t].aR)) for t in ORD}
    if os.path.exists(O+'ephem_own.csv'):
        for r in pd.read_csv(O+'ephem_own.csv').itertuples():
            if int(r.tic) in EP: EP[int(r.tic)]=(EP[int(r.tic)][0]+r.c1,EP[int(r.tic)][1]+r.c0,EP[int(r.tic)][2])
    NB=_nb[_nb.tic.isin(ORD)].reset_index(drop=True)
    if os.path.exists(O+'wide.csv'): NB=pd.concat([NB,pd.read_csv(O+'wide.csv',dtype=dict(source_id='int64'))],ignore_index=True)
    NB.loc[NB.source_id==501262373236497920,'bp_rp']=2.35   # 1.39" companion of 103297660 has no Gaia colour; M dwarf colour from its absolute magnitude (about 9.9)
    NOM={t:((AP[TG[t][2]].mass_flame if np.isfinite(AP[TG[t][2]].mass_flame) else AP[TG[t][2]].mass_gspphot),(AP[TG[t][2]].radius_flame if np.isfinite(AP[TG[t][2]].radius_flame) else AP[TG[t][2]].radius_gspphot)) for t in ORD}
    GR=pd.DataFrame([NB[(NB.tic==t)&(NB.source_id==TG[t][2])].iloc[0] for t in ORD]).set_index('tic'); GR.index=GR.index.astype(int)
    EBV={int(k):v for k,v in json.load(open(S2_+'out/ebv.json')).items()}
    if os.path.exists(O+'ebv_extra.json'): EBV.update({int(k):v for k,v in json.load(open(O+'ebv_extra.json')).items()})
    if os.environ.get('DUST')=='gaia': EBV={t:float(AP[TG[t][2]].ebpminrp_gspphot)/1.25 if hasattr(AP[TG[t][2]],'ebpminrp_gspphot') else EBV[t] for t in ORD}
if os.environ.get('SKSET')=='n':
    # 155873841 is left out: Gaia's spectra show two equal stars
    # northern search (Dec 24): 17 stars, second-check files in skeptic8, fits in n17
    O='/home/claude/skeptic75/data/'; SN='/home/claude/skeptic74/'; _want=[int(x) for x in pd.read_csv(SN+'targets_all.csv').tic if int(x) not in (155873841,)]; NAME={t:'N' for t in _want}; BASE={t:SN for t in _want}; WKRV='/home/claude/np36/work/'
    _t2=pd.read_csv(SN+'targets_ref.csv',dtype=_i).drop_duplicates('tic',keep='last'); _T={int(r.tic):r for r in _t2.itertuples() if int(r.tic) in _want}; _F=pd.read_csv('/home/claude/np36/work/final3.csv').drop_duplicates('tic',keep='last').set_index('tic'); F3=_F
    SEC=json.load(open(SN+'out/sectors.json')); _nb=pd.read_csv(SN+'gaia/neighbours.csv',dtype=dict(source_id='int64')); ORD=[t for t in _want if t in _F.index and t in _T and str(t) in SEC and (_nb.tic==t).any()]
    TG={t:(_T[t].ra,_T[t].dec,int(_T[t].gaia_dr4)) for t in ORD}; EP={t:(float(_F.loc[t].P),float(_F.loc[t].T0),float(_F.loc[t].T14h)) for t in ORD}; SH={t:(float(_F.loc[t].k),float(_F.loc[t].b),float(_F.loc[t].aR)) for t in ORD}
    if os.path.exists(O+'ephem_own.csv'):
        for r in pd.read_csv(O+'ephem_own.csv').itertuples():
            if int(r.tic) in EP: EP[int(r.tic)]=(EP[int(r.tic)][0]+r.c1,EP[int(r.tic)][1]+r.c0,EP[int(r.tic)][2])
    NB=_nb[_nb.tic.isin(ORD)].reset_index(drop=True)
    if os.path.exists(O+'wide.csv'): NB=pd.concat([NB,pd.read_csv(O+'wide.csv',dtype=dict(source_id='int64'))],ignore_index=True)
    if os.path.exists(O+'nbcolour.csv'):   # close neighbours without a Gaia colour: colour from the absolute magnitude (dust added), written by nbcol.py
        for r in pd.read_csv(O+'nbcolour.csv',dtype=dict(source_id='int64')).itertuples(): NB.loc[NB.source_id==r.source_id,'bp_rp']=r.bp_rp
    _A=pd.read_csv(SN+'gaia/tab_ap_xp.csv',dtype=dict(source_id='int64')).drop_duplicates('source_id'); AP={int(r.source_id):r for r in _A.itertuples()}
    NOM={t:((AP[TG[t][2]].mass_flame if np.isfinite(AP[TG[t][2]].mass_flame) else AP[TG[t][2]].mass_gspphot),(AP[TG[t][2]].radius_flame if np.isfinite(AP[TG[t][2]].radius_flame) else AP[TG[t][2]].radius_gspphot)) for t in ORD}
    GR=pd.DataFrame([NB[(NB.tic==t)&(NB.source_id==TG[t][2])].iloc[0] for t in ORD]).set_index('tic'); GR.index=GR.index.astype(int)
    EBV={int(k):v for k,v in json.load(open(SN+'out/ebv.json')).items()} if os.path.exists(SN+'out/ebv.json') else {}
    if os.path.exists(O+'ebv_extra.json'): EBV.update({int(k):v for k,v in json.load(open(O+'ebv_extra.json')).items()})
    if os.environ.get('DUST')=='gaia': EBV={t:float(AP[TG[t][2]].ebpminrp_gspphot)/1.25 for t in ORD}   # these stars lie near the Galactic plane: Gaia's own reddening of the star, not the whole line of sight
    if os.environ.get('DUST')=='min': EBV={t:min(float(AP[TG[t][2]].ebpminrp_gspphot)/1.25,EBV[t]) for t in ORD}   # the smaller of the sky map and Gaia's own value: less dust leaves more room for a hidden pair
if __name__=='__main__':
    for t in ORD:
        P,T0,D=EP[t]; f=_F.loc[t]; n=round((f['T0']-T0)/P); d=(f['T0']-T0-n*P)*1440; g=GR.loc[t]
        print(f"{NAME[t]:10s} {t} G {g.phot_g_mean_mag:.2f} BP-RP {g.bp_rp:.2f} plx {g.parallax:.2f} RUWE {g.ruwe:.2f} Teff {AP[TG[t][2]].teff_gspphot:.0f} M {NOM[t][0]:.2f} R {NOM[t][1]:.2f} E {EBV.get(t)} | P {P:.6f} listed dur {_T[t].duration_h} fit T14 {D:.2f} | k {SH[t][0]:.3f} b {SH[t][1]:.2f} a/R {SH[t][2]:.2f} | list vs refit ephemeris: at BTJD 1700 {d-(f['T0']-1700)/P*(f.P-P)*1440:+.1f}, at 3600 {d+(3600-f['T0'])/P*(f.P-P)*1440:+.1f} min | sectors {len(SEC[str(t)])} | nb<21\" {((NB.tic==t)&(NB.sep<21)&(NB.sep>.2)).sum()}")

for _t in (230240826,):      # no transit model with the star's density fits this dip (shape test), so the later steps leave it out
    for _d in (EP,SH,TG,NAME,BASE):
        try: _d.pop(_t,None)
        except Exception: pass
    ORD=[t for t in ORD if t!=_t]
