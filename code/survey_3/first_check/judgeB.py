# fixed rules of the first survey, in order; first failed rule counts. quick-battery version
import numpy as np, pandas as pd, sys, os; from hr import excess; from astropy.coordinates import SkyCoord; import astropy.units as u
G=pd.read_csv('work/gauntlet.csv').drop_duplicates('tic',keep='last').set_index('tic'); F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); A2=pd.read_csv('work/stageA2.csv').drop_duplicates('tic').set_index('tic'); tw=pd.read_csv('work/twin.csv').drop_duplicates('tic',keep='last').set_index('tic') if os.path.exists('work/twin.csv') else pd.DataFrame(); out=[]
for t,g in G.iterrows():
    f=F.loc[t]; o=dict(tic=t,T=g.Tmag,P=g.P,secs=' '.join(x.split(':')[0] for x in str(A2.loc[t].persec).split()) if t in A2.index else '')
    A={b:(g.get(n,np.nan),g.get('e'+n,np.nan)) for b,n in (('g','zg'),('r','zr'),('i','zi'),('G','Gg'),('RP','Grp'))}; ok={b:v for b,v in A.items() if np.isfinite(v[0]) and np.isfinite(v[1]) and 0<v[1]<2}; main={b:v for b,v in ok.items() if b in('g','r','i','G')}
    o['onstar']=np.sqrt(sum(max(0,v[0]/v[1])**2 for v in main.values())) if main else 0; m=np.nan
    if len(main)>=1:
        w=np.array([1/(v[1]**2+(0.12*max(v[0],.1))**2) for v in main.values()]); x=np.array([v[0] for v in main.values()]); m=(w*x).sum()/w.sum(); o['chi']=((x-m)**2*w).sum(); o['ndf']=len(x)-1
        red=[v for b,v in ok.items() if b in('i','RP','r')]
        if 'g' in main and red: ww=np.array([1/v[1]**2 for v in red]); mr=(ww*np.array([v[0] for v in red])).sum()/ww.sum(); o['br']=(main['g'][0]-mr)/np.hypot(main['g'][1],1/np.sqrt(ww.sum()))
    o['oe']=abs(g.odd-g.even)/np.hypot(g.eodd,g.eeven); o['sec']=g.sec; o['secs_']=g.sec/g.esec; o['shape']=g.get('dchi2_planet',np.nan); k=g.k_p if np.isfinite(g.get('k_p',np.nan)) else np.sqrt(g.depth0/1.2); o['rel']=m; o['Rp']=k*np.sqrt(max(1,m) if np.isfinite(m) else 1)*f.rfl*9.731; o['mt']=g.m_tide; o['emt']=1.3*g.em_tide
    o['hr']=excess(f.bprp4,f.gm,f.plx,.04) if pd.notna(f.plx) else np.nan; o['bprp']=f.bprp4; o['R']=f.rfl; bad=[]
    if f.ruwe>1.6 or pd.notna(f.nss) or pd.notna(f.efreq) or pd.isna(f.plx): bad.append('1 Gaia: binary/poor single-star fit')
    if o['shape']>10: bad.append('3 shape')
    if o['Rp']>2 or not np.isfinite(o['Rp']): bad.append('4 >2 RJ')
    if (o.get('chi',0)>[0,6.63,9.21,11.34][min(3,int(o.get('ndf',0) or 0))] and o.get('ndf',0)>0) or abs(o.get('br',0) or 0)>2.6: bad.append('5 colour')
    if o['oe']>3.5: bad.append('6 odd/even')
    if o['secs_']>3.5 and o['sec']>.08: bad.append('7 second eclipse')
    if np.isfinite(o['mt']) and o['mt']/o['emt']>2 and o['mt']>80: bad.append('8 tides: star')
    if t in tw.index and tw.loc[t].gain_sb2>9 and tw.loc[t].gain_sb2>tw.loc[t].gain_sb1+3: bad.append('8b twin stars in spectra')
    if o['onstar']<5: bad.append('2 on-star not proven (%.1f)'%o['onstar'])
    o['bad']='; '.join(bad); c=SkyCoord(f.ra*u.deg,f.dec*u.deg); o['elat']=c.barycentrictrueecliptic.lat.deg; o['gb']=c.galactic.b.deg; out.append(o)
D=pd.DataFrame(out).set_index('tic'); D.to_csv('work/judgedB.csv'); D['nbad']=D.bad.apply(lambda s:0 if not s else len(s.split(';')))
pd.set_option('display.width',250); S=D[(D.bad=='')|D.bad.str.match(r'^2 on-star not proven \([^)]*\)$')].sort_values('bad'); print(len(D),'through the battery;',(D.bad=='').sum(),'pass everything'); print(S[['T','P','bprp','R','Rp','onstar','rel','oe','sec','shape','mt','emt','hr','elat','secs','bad']].round(2).to_string())
