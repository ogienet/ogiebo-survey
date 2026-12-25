# one table for every candidate: corrected fit + Gaia DR4 star + masses + predicted shape. usage: build3.py out.csv tic:base ...
import sys, os; sys.path.insert(0,'/home/claude'); os.chdir('/home/claude'); import numpy as np, pandas as pd; from gaia import tapdf
out=sys.argv[1]; L=[(int(a.split(':')[0]),a.split(':')[1]) for a in sys.argv[2:]]; W={'first':'/home/claude/work','belt':'/home/claude/belt/work','east':'/home/claude/east/work','last2':'/home/claude/last2/work','n17':'/home/claude/n17/work'}
R={b:pd.read_csv(p+'/final3.csv').set_index('tic') for b,p in W.items() if os.path.exists(p+'/final3.csv')}; F={b:pd.read_csv(p+'/finalists.csv').drop_duplicates('tic').set_index('tic') for b,p in W.items() if os.path.exists(p+'/finalists.csv')}
M={}; V={}
for b,p in W.items():
    V[b]=pd.read_csv(p+'/rvs_results.csv').drop_duplicates('tic',keep='last').set_index('tic') if os.path.exists(p+'/rvs_results.csv') else None
m1=pd.read_csv(W['first']+'/masses3.csv').set_index('tic')[['mt','emt']]; ms=[m1]
for b in ('belt','east'):
    for fn in ('masses_new3.csv','masses_new4.csv','masses_new5.csv','masses_new6.csv','masses_1573b.csv','masses_fin.csv'):
        if os.path.exists(f'{W[b]}/{fn}'): q=pd.read_csv(f'{W[b]}/{fn}').set_index('tic').rename(columns=dict(m_tide='mt',em_tide='emt'))[['mt','emt']]; ms.append(q)
q=pd.read_csv(W['last2']+'/masses3.csv').set_index('tic')[['mt','emt']]; ms.append(q); q=pd.read_csv(W['n17']+'/masses3.csv').set_index('tic')[['mt','emt']]; ms.append(q); MT=pd.concat(ms); MT=MT[~MT.index.duplicated(keep='last')]; T2=pd.concat([pd.read_csv(p+'/twin2.csv') for p in W.values() if os.path.exists(p+'/twin2.csv')]).drop_duplicates('tic',keep='last').set_index('tic')
ids=','.join(str(int(F[b].loc[t].dr4)) for t,b in L)
_n=pd.read_csv('/home/claude/skeptic4/gaia/neighbours.csv',dtype=dict(source_id='int64')).drop_duplicates('source_id'); _x=pd.read_csv('/home/claude/skeptic4/gaia/tab_ap_xp.csv',dtype=dict(source_id='int64')).drop_duplicates('source_id')
g=_n[_n.source_id.isin([int(a) for a in ids.split(',')])][['source_id','ra','dec','phot_g_mean_mag','bp_rp','parallax','parallax_error','ruwe']].rename(columns=dict(source_id='dr4',ra='gra',dec='gdec',phot_g_mean_mag='gm',parallax='plx',parallax_error='eplx')).merge(_x[['source_id','teff_gspphot','logg_gspphot','radius_flame','radius_flame_lower','radius_flame_upper','mass_flame','mass_flame_lower','mass_flame_upper']].rename(columns=dict(source_id='dr4',teff_gspphot='teff',logg_gspphot='logg',radius_flame='r',radius_flame_lower='rl',radius_flame_upper='ru',mass_flame='m',mass_flame_lower='ml',mass_flame_upper='mu')),on='dr4',how='left'); g=g.set_index('dr4')
RJ=71492e3; RS=6.957e8; MJ=1047.57; S=1.3
def rl(q): return 0.49*q**(2/3)/(0.6*q**(2/3)+np.log(1+q**(1/3)))
def mmin(rpa,ms):
    lo,hi=1e-7,0.1
    for _ in range(80): m=np.sqrt(lo*hi); lo,hi=(m,hi) if rl(m)<rpa else (lo,m)
    return hi*ms*MJ
O=[]
for t,b in L:
    r=R[b].loc[t]; f=F[b].loc[t]; s=g.loc[int(f.dr4)]; Rs,Ms=s.r,s.m; eR=np.hypot(0.042*Rs,(s.ru-s.rl)/2); eM=np.hypot(0.05*Ms,(s.mu-s.ml)/2); Rp=r.k*Rs*RS/RJ; eRp=Rp*np.hypot(r.e_k/r.k,eR/Rs); a=(Ms*(r.P/365.25)**2)**(1/3); aRk=a*215.032/Rs; Teq=s.teff*np.sqrt(1/(2*aRk)); rpa=Rp*RJ/(a*1.495979e11); mm=mmin(rpa,Ms)
    eph=lambda mp:1.5*(Ms*MJ/mp)*rpa**3; ax=lambda mp:(1+7/6*eph(mp))/(1-5/6*eph(mp)) if mp>mm else np.nan
    q=[]; mt,emt=(MT.loc[t] if t in MT.index else (np.nan,np.nan)); mt,emt=(np.nan,np.nan) if t==257063503 else (mt,emt)
    if np.isfinite(emt): q.append((mt,S*emt))
    v=V[b].loc[t] if V[b] is not None and t in V[b].index and t!=165157353 else None
    if v is not None: k1=v.Kstar/83.8; q.append((v.K/k1,(v.K84-v.K16)/2/k1))
    w=np.array([1/x[1]**2 for x in q]); Mc=(w*np.array([x[0] for x in q])).sum()/w.sum(); eMc=1/np.sqrt(w.sum())
    O.append(dict(tic=t,base=b,dr4=int(f.dr4),ra=f.ra,dec=f.dec,T=f['T'],G=s.gm,dist=1000/(s.plx+0.03),Teff=s.teff,Rs=Rs,eRs=eR,Ms=Ms,eMs=eM,ruwe=s.ruwe,P=r.P,eP=r.eP,Tc=r['T0']+2457000,eTc=r.eT0,nsec=int(r.nsec),b=r.b,eb=r.e_b,k=r.k,ek=r.e_k,Rp=Rp,eRp=eRp,T14=r.T14,eT14=r.e_T14,depth=r.depth,edepth=r.e_depth,Teq=Teq,a_au=a,onstar=r.onstar,Mt=mt,eMt=S*emt,Mv=q[-1][0] if v is not None else np.nan,eMv=q[-1][1] if v is not None else np.nan,M=Mc,eM=eMc,lim3=max(0,Mc)+3*eMc,starsig=(80-Mc)/eMc,twin=T2.loc[t].twin_best if t in T2.index else np.nan,Mroche=mm,ax05=ax(0.5),ax1=ax(1.0),ax2=ax(2.0),K1=28.4329e3*Ms**(-2/3)*(r.P/365.25)**(-1/3)/1000,tunc27=np.hypot(r.eT0,(4750-r['T0'])/r.P*r.eP)*1440))
X=pd.DataFrame(O).set_index('tic'); X.to_csv(out); pd.set_option('display.width',260); pd.set_option('display.max_columns',90)
print(X[['T','G','P','eP','Tc','eTc','nsec','dist','Teff','Rs','eRs','b','eb','k','ek','Rp','eRp','T14','eT14','depth','edepth','Teq']].round(4).to_string()); print(X[['onstar','Mt','eMt','Mv','eMv','M','eM','lim3','starsig','twin','Mroche','ax05','ax1','ax2','K1','tunc27']].round(3).to_string())
