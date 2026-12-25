# folder northern_fields of the data package: the sixteen candidates added on December 24, 2026, in the same form as the main tables
import sys, os, json, pickle, shutil, numpy as np, pandas as pd
sys.path.insert(0,'/home/claude/n17'); import mktables as M
O='/home/claude/n17/pkg/northern_fields/'; LCD='/home/claude/n17/pkg/lc/'; os.makedirs(O,exist_ok=True); os.makedirs(LCD,exist_ok=True)
T=M.T; NAME=M.NAME; OPEN=25034331; ALL=list(M.ORDER)+[OPEN]; J=json.load(open('/home/claude/n17/tables.json')); HP={int(k):v for k,v in J['HP'].items()}; S2={int(k):v for k,v in J['S'].items()}
f3=pd.read_csv('/home/claude/n17/work/final3.csv').set_index('tic'); sm=pd.read_csv('/home/claude/skeptic5/data/small.csv').drop_duplicates('tic',keep='last').set_index('tic'); sh=pd.read_csv('/home/claude/skeptic5/data/share.csv').set_index('tic')
main=pd.read_csv('/home/claude/v3/pkg3/candidates.csv')
def usable(t):
    R=pd.read_csv(f'/home/claude/skeptic4/out/{t}_sectors.csv'); ok=(R.edap<1)&(R.wcs_dx.abs()<0.35)&(R.wcs_dy.abs()<0.35); return R,ok
# 1 candidates
rows=[]
for t in M.ORDER:
    d=T.loc[t]; f=f3.loc[t]; v=lambda c,p='A_':round(f[p+c],2) if 'A_'+c in f and pd.notna(f['A_'+c]) and f['eA_'+c]<3 else ''
    if t==24790287: v=(lambda g:(lambda c,p='A_':'' if c=='G' else g(c,p)))(v)
    aR=(f.rho*(d.P*86400)**2*6.674e-8/(3*np.pi))**(1/3); R,ok=usable(t); tot=sm.tot[t]
    rows.append(dict(name=NAME[t],tic=t,gaia_dr4_source_id=int(d.dr4),third_check='WEAK' if t in M.W else 'PASS',ra_deg=round(d.ra,6),dec_deg=round(d.dec,6),tess_mag=round(d['T'],3),gaia_g=round(d.G,3),period_d=round(d.P,8),period_err_d=float('%.2g'%d.eP),mid_transit_bjd_tdb=round(d.Tc,5),mid_transit_err_d=round(d.eTc,5),tess_sectors=int(d.nsec),sectors_in_size_fit=int(ok.sum()),depth_ppm=int(round(d.depth,-1)),depth_err_ppm=int(round(d.edepth,-1)),duration_h=round(d.T14,3),duration_err_h=round(d.eT14,3),radius_ratio=round(d.k,4),radius_ratio_err=round(d.ek,4),impact_parameter=round(d.b,2),impact_err=round(d.eb,2),a_over_rstar_from_transit=round(aR,2),a_over_rstar_from_gaia=round((74.6*d.Ms*d.P**2)**(1/3)/d.Rs,2),planet_radius_rjup=round(d.Rp,2),planet_radius_err_rjup=round(d.eRp,2),semi_major_axis_au=round(d.a_au,4),equilibrium_temp_k=int(round(d.Teq)),distance_pc=int(round(d.dist)),star_teff_k=int(round(d.Teff)),star_radius_rsun=round(d.Rs,3),star_radius_err=round(d.eRs,3),star_mass_msun=round(d.Ms,3),star_mass_err=round(d.eMs,3),target_fraction_of_tess_light=round(sh.c15[t],2),depth_ratio_ztf_g=v('g'),depth_ratio_ztf_g_err=v('g','eA_'),depth_ratio_ztf_r=v('r'),depth_ratio_ztf_r_err=v('r','eA_'),depth_ratio_ztf_i=v('i'),depth_ratio_ztf_i_err=v('i','eA_'),depth_ratio_gaia_g=v('G'),depth_ratio_gaia_g_err=v('G','eA_'),dip_on_star_sigma=round(d.onstar,1),companion_mass_tides_mjup=round(d.Mt,1),companion_mass_tides_err=round(d.eMt,1),companion_mass_spectra_mjup=round(d.Mv,1),companion_mass_spectra_err=round(d.eMv,1),companion_mass_mjup=round(d.M,1),companion_mass_err_mjup=round(d.eM,1),companion_mass_upper_3sigma_mjup=int(round(d.lim3)),planet_vs_small_star_sigma=round(S2[t],1),third_check_planet_vs_small_star_sigma=round(float(np.sign(tot)*abs(tot)**.5),1),planet_vs_hidden_pair_dchi2=round(HP[t],1),similar_star_pair_dlnL=round(d.twin,1),minimum_mass_roche_mjup=round(d.Mroche,2),axis_ratio_at_1_mjup=round(d.ax1,3),rv_semi_amplitude_at_1_mjup_m_s=int(round(d.K1)),transit_time_error_end_2027_min=round(d.tunc27,1)))
C=pd.DataFrame(rows); assert list(C.columns)==list(main.columns); C.insert(len(C.columns),'planet_odds_pct',[M.ODDS[t][0] for t in M.ORDER]); C.insert(len(C.columns),'planet_odds_cautious_pct',[M.ODDS[t][1] for t in M.ORDER]); C.to_csv(O+'candidates_41_56.csv',index=False)
# 2 the 52 signals that passed the automatic round
q=pd.read_csv('/home/claude/n17/pkg_src/signals_raw.csv'); assert len(q)==52
def outcome(r):
    if r.tic in NAME: return 'candidate, '+('weak' if r.tic in M.W else 'solid')
    if r.tic==OPEN: return 'open: nearly grazing, size uncertain by 55%'
    return {'likely':'open: good odds, but low cautious odds or a warning sign','unclear':'open: unclear','thrown out':'planet odds below 20%','already known':'already listed'}[r.group]
q.insert(0,'name',[NAME.get(t,'') for t in q.tic]); q['outcome']=[outcome(r) for r in q.itertuples()]; q=q.drop(columns='group').rename(columns=dict(year_days='period_d',mid_dip_btjd='mid_dip_btjd',dip_pct='depth_pct',radius_jupiters='radius_rjup_first_estimate',radius_error='radius_err',planet_pct='planet_odds_pct',planet_cautious_pct='planet_odds_cautious_pct',main_alternative='likeliest_alternative')); q=q[['name','tic','ra_deg','dec_deg','tess_mag','period_d','mid_dip_btjd','depth_pct','radius_rjup_first_estimate','radius_err','planet_odds_pct','planet_odds_cautious_pct','likeliest_alternative','outcome','note']]
q['_n']=[int(n.split('-')[1]) if n else 999 for n in q.name]; q=q.sort_values(['_n','planet_odds_pct'],ascending=[True,False]).drop(columns='_n'); q.to_csv(O+'signals_52.csv',index=False); print(q.outcome.value_counts().to_string())
# 3 fields
F=[('sector 14 camera 1',2415723,1703,80),('sector 14 camera 2',897842,525,43),('sector 15 camera 1',1740106,1731,164),('sector 16 camera 1',1578694,1676,179),('sector 16 camera 2',1035602,1192,94),('sector 16 camera 4 (part)',127174,40,7),('sector 17 camera 2',1023176,1138,137),('sector 18 camera 2',1210393,1872,181),('sector 18 camera 3',742744,969,70),('sector 19 camera 1',1051481,1669,160),('sector 19 camera 2',713153,1053,103)]
F=pd.DataFrame(F,columns=['field','light_curves_searched','signals_flagged_by_first_cuts','unlisted_repeating_signals']); assert F.light_curves_searched.sum()==12536088 and F.signals_flagged_by_first_cuts.sum()==13568 and F.unlisted_repeating_signals.sum()==1218; F.to_csv(O+'fields_searched.csv',index=False)
b1=pd.read_csv('/home/claude/n17/fates/north_b_stars.csv'); b2=pd.read_csv('/home/claude/n17/fates/north_b_signals.csv'); b1.to_csv(O+'stars_checked_in_four_of_the_fields.csv',index=False); b2.to_csv(O+'unlisted_signals_in_four_of_the_fields.csv',index=False)
# 4 transit times
nm=lambda t:NAME.get(int(t),'TIC %d'%t)
t=pd.read_csv('/home/claude/n17/work/ttimes_new.csv'); t=t[t.tic.isin(ALL)].rename(columns=dict(e='error_d')); t.insert(0,'name',t.tic.map(nm)); t['bjd_tdb']=(t['T']+2457000).round(5); t['error_d']=t.error_d.round(5); t[['name','tic','sector','epoch','bjd_tdb','error_d']].sort_values(['tic','sector']).to_csv(O+'transit_times.csv',index=False); n=t.groupby('tic').size(); assert all(n[k]==T.nsec[k] for k in M.ORDER)
# 5 single dips
d=pd.read_csv('/home/claude/skeptic5/data/events2.csv'); d=d[d.tic.isin(ALL)]; d=d.assign(name=d.tic.map(nm))[['name','tic','sec','n','tc','A','e','fI','fL','fR','full']].rename(columns=dict(sec='sector',n='epoch_n',tc='mid_btjd',A='depth_pct',e='depth_err_pct',fI='dip_coverage',fL='before_coverage',fR='after_coverage',full='enough_clean_data')); d.round(4).to_csv(O+'single_dips.csv',index=False); print('single dips with enough clean data',int(d[d.enough_clean_data&d.tic.isin(M.ORDER)].shape[0]))
# 6 second check by sector, 7 light curves
S=[]; bad=pd.read_csv('/home/claude/skeptic5/data/badsec.csv')
from stageC2 import series
for k in ALL:
    R,ok=usable(k); x=R[['sec','cad_s','nev','dap','edap','dprf','edprf','offE','eE','offN','eN']].copy(); x.insert(0,'tic',k); x['used_in_fit']=ok.values; S.append(x); out=[]; L=np.load(f'/home/claude/skeptic4/out/{k}_lc.npy')
    for r in R[ok].itertuples():
        l=L[L[:,2]==r.sec]; dd=np.diff(l[:,1]); s=1.4826*np.median(np.abs(dd-np.median(dd)))/np.sqrt(2); out.append(pd.DataFrame(dict(bjd_tdb=np.round(l[:,0]+2457000,5),band='TESS',relative_flux=np.round(l[:,1],5),error=round(s,5),exposure_s=round(r.cad_s),tess_sector=int(r.sec),depth_scale=round(r.dprf/r.dap,3))))
    z=pickle.load(open(f'/home/claude/n17/work/ztf/{k}.pkl','rb'))
    for fid,bn in ((1,'ZTF_g'),(2,'ZTF_r'),(3,'ZTF_i')):
        s=series(z,fid) if z is not None else None
        if s is None: continue
        X,Y,E=s; i=np.argsort(X); out.append(pd.DataFrame(dict(bjd_tdb=np.round(X[i]+2457000,5),band=bn,relative_flux=np.round(1+Y[i],5),error=np.round(0.921*E[i],5),exposure_s=30,tess_sector='',depth_scale=1.0)))
    g=pd.read_csv(f'/home/claude/skeptic4/gaia/{k}_EPOCH_PHOTOMETRY.dat')
    for b,bn in (('g','Gaia_G'),('bp','Gaia_BP'),('rp','Gaia_RP')):
        x=g[[f'{b}_obs_time',f'{b}_flux',f'{b}_flux_error']].dropna().to_numpy(float); m=np.median(x[:,1]); out.append(pd.DataFrame(dict(bjd_tdb=np.round(x[:,0]+2455197.5-19.5/86400,5),band=bn,relative_flux=np.round(x[:,1]/m,5),error=np.round(x[:,2]/m,5),exposure_s=45,tess_sector='',depth_scale=1.0)))
    z=pd.concat(out); z.to_csv(f'{LCD}TIC_{k}.csv',index=False); print(nm(k),len(z),z.band.value_counts().to_dict(),flush=True)
S=pd.concat(S).rename(columns=dict(sec='tess_sector',cad_s='cadence_s',nev='transits',dap='depth_aperture_pct',edap='depth_aperture_err',dprf='depth_on_star_pct',edprf='depth_on_star_err',offE='dip_offset_east_arcsec',eE='dip_offset_east_err',offN='dip_offset_north_arcsec',eN='dip_offset_north_err')); S.round(4).to_csv(O+'second_check_by_sector.csv',index=False)
# 8 third check, one row per star
tw=pd.read_csv('/home/claude/skeptic5/data/twin3.csv').groupby('tic').tot.min(); si=pd.read_csv('/home/claude/skeptic5/data/single2.csv').set_index('tic'); ap=pd.read_csv('/home/claude/skeptic5/data/aper.csv'); ap=ap[ap.r==1.0].set_index('tic')
Q=[]
for k in ALL:
    tot=sm.tot[k]; Q.append(dict(name=nm(k),tic=k,verdict='open, nearly grazing' if k==OPEN else 'weak' if k in M.W else 'solid',tess_depth_pct=round(ap.cor[k],3),tess_depth_err=round(ap.ecor[k],3),planet_radius_rjup=round(sm.Rp[k],2),planet_vs_hidden_pair_dchi2=round(HP[k],1) if k in HP else '',planet_vs_small_star_sigma=round(float(np.sign(tot)*abs(tot)**.5),1),planet_vs_two_similar_stars_dchi2=round(tw[k],1),single_dips_measured=int(si.n[k]),single_dips_below_2_sigma=int(si.n2[k]),expected_below_2_sigma=round(si.exp2[k],1),star_share_of_tess_light_1px=round(sh.c10[k],2),star_share_of_tess_light_1p5px=round(sh.c15[k],2)))
Q=pd.DataFrame(Q); Q.to_csv(O+'third_check_results.csv',index=False); print(Q.to_string())
shutil.copy('/home/claude/n17/fig4.png',O+'figure4_transits_41_56.png'); print(os.popen(f'ls -la {O} {LCD}').read())
