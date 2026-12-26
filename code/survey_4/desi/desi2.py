# DESI DR1 single-exposure velocities: relative zero points from the other stars of the same exposures, then a circular orbit with period and phase fixed by the transits; control stars give the real error
import sys; sys.path.insert(0,'/home/claude/s4'); import numpy as np, pandas as pd, mk4 as M; from astropy.io import fits; from astropy.time import Time; from astropy.coordinates import SkyCoord, EarthLocation; import astropy.units as u
e=fits.getdata('exposures-iron.fits',1)
def nat(a): a=np.asarray(a); return a.byteswap().view(a.dtype.newbyteorder()) if a.dtype.byteorder=='>' else a
def load(hp):
    t=fits.getdata(f'rvtab_exp_{hp}.fits',1); fm=fits.getdata(f'rvtab_exp_{hp}.fits',2); d=pd.DataFrame({c:nat(t[c]) for c in ('TARGETID','EXPID','VRAD','VRAD_ERR','TEFF','LOGG','FEH','VSINI','SN_R','RVS_WARN','SUCCESS')}); d['petal']=nat(fm['PETAL_LOC']).astype(int); d['fs']=nat(fm['FIBERSTATUS']).astype(int); d['sp']=[str(x).strip() for x in t['RR_SPECTYPE']]; d['ra']=nat(fm['TARGET_RA']); d['dec']=nat(fm['TARGET_DEC']); return d
def go(tic,tid,hp,emax=.45):
    r=M.T.loc[tic]; d=load(hp); me=d[d.TARGETID==tid].sort_values('EXPID').set_index('EXPID'); E=list(me.index); print('\n',M.NAME[tic],tic,'exposures',E,'v',me.VRAD.round(2).tolist(),'+-',me.VRAD_ERR.round(2).tolist(),'S/N',me.SN_R.round(0).tolist(),'Teff',me.TEFF.round(0).tolist(),'logg',me.LOGG.round(2).tolist(),'[Fe/H]',me.FEH.round(2).tolist(),'vsini',me.VSINI.round(1).tolist(),'warn',me.RVS_WARN.tolist())
    g=d[(d.RVS_WARN==0)&(d.fs==0)&d.SUCCESS&(d.sp=='STAR')&d.EXPID.isin(E)]; p=g.pivot_table(index='TARGETID',columns='EXPID',values='VRAD')[E].dropna(); pe=g.pivot_table(index='TARGETID',columns='EXPID',values='VRAD_ERR')[E].loc[p.index]; ok=(pe.max(axis=1)<emax)&(p.index!=tid); c=p[ok].values; ce=pe[ok].values
    # zero point per exposure: median of (star minus its own mean), iterated with clipping
    z=np.zeros(len(E))
    for _ in range(20):
        q=c-z; m=q.mean(1,keepdims=True); res=q-m; s=1.4826*np.median(np.abs(res)); w=(np.abs(res).max(1)<5*s); z=z+np.array([np.median(res[w,i]) for i in range(len(E))]); z-=z[0]
    q=c-z; res=q-q.mean(1,keepdims=True); s1=1.4826*np.median(np.abs(res))*np.sqrt(len(E)/(len(E)-1)); print('  control stars',len(c),'zero points',z.round(2),'scatter of one velocity %.2f km/s (their own errors %.2f)'%(s1,np.median(ce)))
    loc=EarthLocation.from_geodetic(-111.5997*u.deg,31.9634*u.deg,2120*u.m); mjd=np.array([float(e['MJD'][e['EXPID']==x][0])+float(e['EXPTIME'][e['EXPID']==x][0])/172800 for x in E]); tt=Time(mjd,format='mjd',scale='utc',location=loc); bjd=(tt.tdb+tt.light_travel_time(SkyCoord(r.ra*u.deg,r.dec*u.deg))).jd; ph=((bjd-r.Tc)/r.P)%1; x=-np.sin(2*np.pi*ph); dx=x-x.mean(); S=(dx**2).sum()
    v=me.VRAD.values-z; K=(dx*(v-v.mean())).sum()/S; Kc=((c-z)*dx).sum(1)/S; med=np.median(Kc); sK=1.4826*np.median(np.abs(Kc-med)); a=np.sort(np.abs(Kc-med)); print('  BJD',bjd.round(4),'phase',ph.round(3),'corrected v',v.round(2)); print('  swing K = %.2f km/s; control stars: median %.2f, scatter %.2f, 95%% within %.2f, 99.7%% within %.2f'%(K,med,sK,a[int(.95*len(a))],a[min(len(a)-1,int(.997*len(a)))]))
    kmj=r.K1/1000; print('  1 MJ gives %.3f km/s -> companion %.1f +- %.1f MJ; 3-sigma limit %.0f MJ (negative counted as zero)'%(kmj,K/kmj,sK/kmj,(max(K,0)+3*sK)/kmj)); return dict(tic=tic,K=K,eK=sK,M=K/kmj,eM=sK/kmj,ph=ph.tolist(),v=v.tolist(),s1=s1,n=len(c),z=z.tolist(),bjd=bjd.tolist())
if __name__=='__main__':
    import json; o=[go(147897925,2305843017103181879,7526),go(198146616,2305843020378935367,10649)]; go(147897925,2305843017103181879,7526,.3); go(198146616,2305843020378935367,10649,.3); json.dump(o,open('desi.json','w'))
