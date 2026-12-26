# DESI DR1 single-exposure velocities of Ogiebo-61 (TIC 147897925): relative zero points from the other stars of the same three exposures, then a circular orbit with period and phase fixed by the transits
import sys; sys.path.insert(0,'/home/claude/s4'); import numpy as np, pandas as pd, mk4 as M; from astropy.io import fits; from astropy.table import Table; from astropy.time import Time; from astropy.coordinates import SkyCoord, EarthLocation; import astropy.units as u
t=Table(fits.getdata('rvtab_exp_7526.fits',1)); fm=Table(fits.getdata('rvtab_exp_7526.fits',2)); e=Table(fits.getdata('exposures-iron.fits',1)); TID=2305843017103181879
d=pd.DataFrame({c:np.asarray(t[c]).byteswap().view(np.asarray(t[c]).dtype.newbyteorder()) if np.asarray(t[c]).dtype.byteorder=='>' else np.asarray(t[c]) for c in ('TARGETID','EXPID','VRAD','VRAD_ERR','TEFF','LOGG','FEH','VSINI','SN_R','SN_Z','SN_B','RVS_WARN','SUCCESS')}); d['petal']=np.asarray(fm['PETAL_LOC']).astype(int); d['fs']=np.asarray(fm['FIBERSTATUS']).astype(int); d['fiber']=np.asarray(fm['FIBER']).astype(int); d['sp']=[str(x).strip() for x in t['RR_SPECTYPE']]
print(d.groupby('EXPID').agg(n=('VRAD','size'),sn=('SN_R','median'),err=('VRAD_ERR','median')))
E=sorted(d.EXPID.unique()); g=d[(d.RVS_WARN==0)&(d.fs==0)&d.SUCCESS&(d.VRAD_ERR<1.0)&(d.sp=='STAR')]; p=g.pivot_table(index='TARGETID',columns='EXPID',values='VRAD').dropna(); pe=g.pivot_table(index='TARGETID',columns='EXPID',values='VRAD_ERR').loc[p.index]; pet=g.drop_duplicates('TARGETID').set_index('TARGETID').petal.loc[p.index]; print(len(p),'stars with three good velocities; petals',pet.value_counts().to_dict())
me=d[d.TARGETID==TID].set_index('EXPID').loc[E]; print(me[['VRAD','VRAD_ERR','TEFF','LOGG','FEH','VSINI','SN_R','petal','fiber']])
o=p[p.index!=TID]; oe=pe.loc[o.index]
def zero(o,oe):
    # differences to the first exposure
    r=[]
    for b in E[1:]:
        x=(o[b]-o[E[0]]).values; s=np.hypot(oe[b],oe[E[0]]).values; m=np.median(x); 
        for _ in range(10): sc=1.4826*np.median(np.abs(x-m)); k=np.abs(x-m)<4*max(sc,.2); w=1/(s[k]**2+.3**2); m=(w*x[k]).sum()/w.sum()
        r.append((m,1.4826*np.median(np.abs(x-m)),k.sum(),1.4826*np.median(np.abs(x-m)/s)))
    return r
print('zero points against the first exposure (km/s, scatter, stars, scatter in errors):'); z=zero(o,oe); print('  all',[(round(a,2),round(b,2),n,round(c,2)) for a,b,n,c in z]); br=o[(oe.max(axis=1)<.35)]; zb=zero(br,oe.loc[br.index]); print('  precise stars only',[(round(a,2),round(b,2),n,round(c,2)) for a,b,n,c in zb]); same=o[pet.loc[o.index]==me.petal.iloc[0]]; 
if len(same)>15: zs=zero(same,oe.loc[same.index]); print('  same petal',[(round(a,2),round(b,2),n,round(c,2)) for a,b,n,c in zs])
np.save('zero.npy',np.array([0]+[a[0] for a in z]))
T=M.T.loc[147897925]; mjd=np.array([float(e['MJD'][e['EXPID']==x][0])+float(e['EXPTIME'][e['EXPID']==x][0])/86400/2 for x in E]); loc=EarthLocation.of_site('Kitt Peak') if False else EarthLocation.from_geodetic(-111.5997*u.deg,31.9634*u.deg,2120*u.m); tt=Time(mjd,format='mjd',scale='utc',location=loc); bjd=(tt.tdb+tt.light_travel_time(SkyCoord(T.ra*u.deg,T.dec*u.deg))).jd; ph=((bjd-T.Tc)/T.P)%1; print('BJD',bjd,'phase',ph.round(3),'timing error (min)',np.hypot(T.eTc,(bjd-T.Tc)/T.P*T.eP).max()*1440)
np.savez('desi61.npz',bjd=bjd,ph=ph,v=me.VRAD.values,ev=me.VRAD_ERR.values)
