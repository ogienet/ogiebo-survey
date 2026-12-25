# light-curve files for the data package: the TESS photometry the final fits used, plus the ZTF and Gaia points
import numpy as np, pandas as pd, os, sys
T=pd.read_csv('/home/claude/plan/table_v2.csv').set_index('tic'); ids=[(int(t),T.base[t]) for t in T.index]+[(406537067,'first'),(274928255,'east')]; S=[]
for t,b in ids:
    SK='/home/claude/'+('skeptic' if b=='first' else 'skeptic2'); L=np.load(f'{SK}/out/{t}_lc.npy'); R=pd.read_csv(f'{SK}/out/{t}_sectors.csv'); ok=(R.edap<1)&(R.wcs_dx.abs()<0.35)&(R.wcs_dy.abs()<0.35)
    if t==388135363: ok&=(R.sec!=24)
    q=R[['sec','cad_s','nev','dap','edap','dprf','edprf','offE','eE','offN','eN']].copy(); q.insert(0,'tic',t); q['used_in_fit']=ok.values; S.append(q); out=[]
    for r in R[ok].itertuples():
        l=L[L[:,2]==r.sec]; d=np.diff(l[:,1]); s=1.4826*np.median(np.abs(d-np.median(d)))/np.sqrt(2)
        out.append(pd.DataFrame(dict(bjd_tdb=np.round(l[:,0]+2457000,5),band='TESS',relative_flux=np.round(l[:,1],5),error=round(s,5),exposure_s=round(r.cad_s),tess_sector=int(r.sec),depth_scale=round(r.dprf/r.dap,3))))
    o=pd.read_csv(f'/home/claude/pkg2/lc_old/TIC_{t}.csv'); o=o[o.band!='TESS'].copy(); o['bjd_tdb']=o.bjd_tdb.round(5); o['relative_flux']=o.relative_flux.round(5); o['error']=o.error.round(5); o['exposure_s']=o.exposure_s.round().astype(int); o['tess_sector']=''; o['depth_scale']=1.0
    z=pd.concat(out+[o]); z.to_csv(f'/home/claude/pkg2/lightcurves/TIC_{t}.csv',index=False); print(t,len(z),z.band.value_counts().to_dict(),flush=True)
S=pd.concat(S).rename(columns=dict(sec='tess_sector',cad_s='cadence_s',nev='transits',dap='depth_aperture_pct',edap='depth_aperture_err',dprf='depth_on_star_pct',edprf='depth_on_star_err',offE='dip_offset_east_arcsec',eE='dip_offset_east_err',offN='dip_offset_north_arcsec',eN='dip_offset_north_err')); S.round(4).to_csv('/home/claude/pkg2/second_check_by_sector.csv',index=False); print(len(S))
