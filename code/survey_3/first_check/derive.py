# derived parameters for the final list; mass limits; predicted tidal shape
import numpy as np, pandas as pd, json, urllib.request, time; from gaia import tapdf
R=pd.read_csv('work/final.csv').set_index('tic'); F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); M=pd.read_csv('work/masses.csv').set_index('tic'); V=pd.read_csv('work/rvs_results.csv').set_index('tic')
ids=list(R.index); q=','.join(str(int(F.loc[t].dr4)) for t in ids)
g=tapdf(f"SELECT g.source_id AS dr4,g.phot_g_mean_mag AS gm,g.parallax AS plx,g.parallax_error AS eplx,g.ruwe,g.pmra,g.pmdec,x.teff_gspphot AS teff,x.teff_gspphot_lower AS tl,x.teff_gspphot_upper AS tu,x.logg_gspphot AS logg,x.radius_flame AS r,x.radius_flame_lower AS rl,x.radius_flame_upper AS ru,x.mass_flame AS m,x.mass_flame_lower AS ml,x.mass_flame_upper AS mu,x.mh_gspphot AS mh FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.ap_xp AS x ON g.source_id=x.source_id WHERE g.source_id IN ({q})").set_index('dr4')
RJ=71492e3; RS=6.957e8; MJ=1047.57
def rl(q): return 0.49*q**(2/3)/(0.6*q**(2/3)+np.log(1+q**(1/3)))
def mmin(rpa,ms):
    lo,hi=1e-7,0.1
    for _ in range(80):
        m=np.sqrt(lo*hi)
        if rl(m)<rpa: lo=m
        else: hi=m
    return hi*ms*MJ
def shape(rpa,mp,ms,h2): # first-order triaxial figure, synchronous rotation (Correia 2014 convention)
    e=h2*(ms*MJ/mp)*rpa**3; return 1+7/6*e,1-e/3,1-5/6*e
O=[]
for t in ids:
    r=R.loc[t]; s=g.loc[int(F.loc[t].dr4)]; Rs=s.r; Ms=s.m; eR=np.hypot(0.042*Rs,(s.ru-s.rl)/2); eM=np.hypot(0.05*Ms,(s.mu-s.ml)/2)
    Rp=r.k*Rs*RS/RJ; eRp=Rp*np.hypot(r.e_k/r.k,eR/Rs); aR=r.aR; a_au=(Ms*(r.P/365.25)**2)**(1/3); aRk=a_au*215.032/Rs; Teq=s.teff*np.sqrt(1/(2*aRk)); rpa=Rp*RJ/(a_au*1.495979e11); d=1000/(s.plx+0.03); mm=mmin(rpa,Ms)
    o=dict(tic=t,dr4=int(F.loc[t].dr4),ra=F.loc[t].ra,dec=F.loc[t].dec,Tmag=F.loc[t]['T'],G=s.gm,dist_pc=d,Teff=s.teff,Rs=Rs,eRs=eR,Ms=Ms,eMs=eM,P=r.P,T0=r.T0,b=r.b,eb=r.e_b,k=r.k,ek=r.e_k,rho=r.rho,erho=r.e_rho,T14=r.T14h,dil=r.dil,Rp=Rp,eRp=eRp,a_au=a_au,aRk=aRk,Teq=Teq,Mroche=mm,nsec=len([1 for x in str(F.loc[t].persec).split()]),ruwe=s.ruwe)
    if t in M.index: o.update(mt=M.loc[t].m_tide,emt=M.loc[t].em_tide,mt3=max(0,M.loc[t].m_tide)+3*M.loc[t].em_tide,mt2=max(0,M.loc[t].m_tide)+2*M.loc[t].em_tide)
    if t in V.index: o.update(K=V.loc[t].K,K16=V.loc[t].K16,K84=V.loc[t].K84,mrv2=V.loc[t].Mmax2,mrv3=V.loc[t].Mmax3,dl=V.loc[t].dlnL_star)
    for mp in (0.5,1,2):
        L,I,S=shape(rpa,mp,Ms,1.5); o[f'ax{mp}']=L/S if mp>mm else np.nan
    O.append(o)
D=pd.DataFrame(O).set_index('tic')
# cross-check stellar radii against the TESS Input Catalog
for t in D.index:
    try:
        j=json.loads(urllib.request.urlopen(f'https://exofop.ipac.caltech.edu/tess/target.php?id={t}&json',timeout=60).read()); sp=j.get('stellar_parameters',[]); v=[(x.get('srad'),x.get('mass'),x.get('teff')) for x in sp if x.get('srad')]; D.loc[t,'R_tic']=float(v[-1][0]) if v else np.nan; D.loc[t,'Teff_tic']=float(v[-1][2]) if v and v[-1][2] else np.nan
    except Exception as e: D.loc[t,'R_tic']=np.nan
D.to_csv('work/derived.csv'); pd.set_option('display.width',260); pd.set_option('display.max_columns',60)
print(D[['Tmag','dist_pc','Teff','Teff_tic','Rs','R_tic','Ms','P','k','Rp','eRp','a_au','Teq','rho','ruwe','nsec']].round(3).to_string()); print(D[['Mroche','mt','emt','mt2','mt3','K','mrv2','mrv3','dl','ax0.5','ax1','ax2']].round(2).to_string())
# reference planets
for n,rp,ms,a_au,mp in (('WASP-103 b',1.528,1.22,0.01985,1.49),('WASP-12 b',1.90,1.43,0.0234,1.47),('WASP-121 b',1.753,1.36,0.02596,1.157),('Jupiter mass at 1 AU',1,1,1,1)):
    rpa=rp*RJ/(a_au*1.495979e11); L,I,S=shape(rpa,mp,ms,1.5); print(n,'axis ratio %.3f'%(L/S),'Mroche %.2f'%mmin(rpa,ms))
