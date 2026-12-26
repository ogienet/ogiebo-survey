# DESI DR1 single-exposure velocities of Ogiebo-61 and Ogiebo-63 with every star of the same three exposures as control
import sys,glob,json; sys.path.insert(0,'/home/claude/s4'); import numpy as np, pandas as pd, mk4 as M; from astropy.io import fits; from astropy.time import Time; from astropy.coordinates import SkyCoord, EarthLocation; import astropy.units as u
e=fits.getdata('exposures-iron.fits',1)
def nat(a): a=np.asarray(a); return a.byteswap().view(a.dtype.newbyteorder()) if a.dtype.byteorder=='>' else a
def load(f):
    h=fits.open(f); t=h[1].data; fm=h[2].data; sc=h[3].data; d=pd.DataFrame({c:nat(t[c]) for c in ('TARGETID','EXPID','VRAD','VRAD_ERR','TEFF','LOGG','FEH','VSINI','SN_R','RVS_WARN','SUCCESS')}); d['petal']=nat(fm['PETAL_LOC']).astype(int); d['fs']=nat(fm['FIBERSTATUS']).astype(int); d['fiber']=nat(fm['FIBER']).astype(int); d['sp']=[str(x).strip() for x in t['RR_SPECTYPE']]; d['G']=nat(fm['GAIA_PHOT_G_MEAN_MAG']); d['fx']=nat(fm['FIBERASSIGN_X']); d['fy']=nat(fm['FIBERASSIGN_Y']); return d
ALL=pd.concat([load(f) for f in glob.glob('hp/*.fits')]).drop_duplicates(['TARGETID','EXPID'])
def go(tic,tid,E,emax=.35,petal=False,show=True,teff=(4500,6800)):
    r=M.T.loc[tic]; d=ALL[ALL.EXPID.isin(E)]; me=d[d.TARGETID==tid].set_index('EXPID').loc[E]; g=d[(d.RVS_WARN==0)&(d.fs==0)&d.SUCCESS&(d.sp=='STAR')]; p=g.pivot_table(index='TARGETID',columns='EXPID',values='VRAD')[E].dropna(); a=g.groupby('TARGETID').agg(err=('VRAD_ERR','max'),teff=('TEFF','median'),petal=('petal','first'),G=('G','first'),fx=('fx','first'),fy=('fy','first'),sn=('SN_R','min'),logg=('LOGG','median')).loc[p.index]
    ok=(a.err<emax)&(p.index!=tid)&a.teff.between(*teff)&(a.logg>3.5); 
    if petal: ok&=(a.petal==me.petal.iloc[0])
    c=p[ok].values; A=a[ok]; z=np.zeros(len(E))
    for _ in range(30):
        q=c-z; res=q-q.mean(1,keepdims=True); s=1.4826*np.median(np.abs(res)); w=np.abs(res).max(1)<5*s; z=z+np.array([np.median(res[w,i]) for i in range(len(E))]); z-=z[0]
    q=c-z; res=q-q.mean(1,keepdims=True); s1=1.4826*np.median(np.abs(res))*np.sqrt(len(E)/(len(E)-1))
    loc=EarthLocation.from_geodetic(-111.5997*u.deg,31.9634*u.deg,2120*u.m); mjd=np.array([float(e['MJD'][e['EXPID']==x][0])+float(e['EXPTIME'][e['EXPID']==x][0])/172800 for x in E]); tt=Time(mjd,format='mjd',scale='utc',location=loc); bjd=(tt.tdb+tt.light_travel_time(SkyCoord(r.ra*u.deg,r.dec*u.deg))).jd; ph=((bjd-r.Tc)/r.P)%1; x=-np.sin(2*np.pi*ph); dx=x-x.mean(); S=(dx**2).sum(); v=me.VRAD.values-z; K=(dx*(v-v.mean())).sum()/S; Kc=(q*dx).sum(1)/S; b=np.median(Kc); sK=1.4826*np.median(np.abs(Kc-b)); kmj=r.K1/1000; srt=np.sort(np.abs(Kc-b)); out=(np.abs(Kc-b)>5*sK).mean()
    if show: print(f"{M.NAME[tic]} controls {len(c)} (err<{emax}{', same petal' if petal else ''}) zero {z.round(2)} one velocity {s1:.2f} km/s | v {v.round(2)} at phase {ph.round(3)} | K = {K:+.2f}, controls scatter {sK:.2f} (68% within {srt[int(.683*len(srt))]:.2f}, 95% within {srt[int(.954*len(srt))]:.2f}; {100*out:.0f}% real movers beyond 5 sigma) | {K/kmj:+.1f} +- {sK/kmj:.1f} MJ, 3 sigma limit {(max(K,0)+3*sK)/kmj:.1f} MJ")
    return dict(tic=tic,E=E,K=K,sK=sK,z=z.tolist(),s1=s1,n=len(c),v=v.tolist(),ph=ph.tolist(),bjd=bjd.tolist(),kmj=kmj,Kc=Kc,A=A,res=res,ev=me.VRAD_ERR.tolist(),raw=me.VRAD.tolist(),fxy=(float(me.fx.iloc[0]),float(me.fy.iloc[0])),petal=int(me.petal.iloc[0]),me=me)
S={147897925:(2305843017103181879,[122533,122642,126408]),198146616:(2305843020378935367,[126886,130787,131955])}
if __name__=='__main__':
    for t,(i,E) in S.items():
        for em in (.25,.35,.5): go(t,i,E,em)
        for em in (.35,.5): go(t,i,E,em,True)
