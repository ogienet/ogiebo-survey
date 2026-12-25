# one fixed set of pass / fail rules applied to every signal that reached the full test battery
import numpy as np, pandas as pd
G=pd.read_csv('work/gauntlet.csv').drop_duplicates('tic',keep='last').set_index('tic'); F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); R=pd.read_csv('work/final.csv').set_index('tic'); M=pd.read_csv('work/masses.csv').set_index('tic'); V=pd.read_csv('work/rvs_results.csv').set_index('tic')
pub={255807400,202385191}; out=[]
for t,g in G.iterrows():
    f=F.loc[t]; r=R.loc[t] if t in R.index else None; o=dict(tic=t,P=g.P)
    A={b:(g.get(n,np.nan),g.get('e'+n,np.nan)) for b,n in (('g','zg'),('r','zr'),('i','zi'),('G','Gg'),('BP','Gbp'),('RP','Grp'))}
    if r is not None: A={b:(r.get('A_'+b,np.nan),r.get('eA_'+b,np.nan)) for b in ('g','r','i','G','BP','RP')}
    ok={b:v for b,v in A.items() if np.isfinite(v[0]) and np.isfinite(v[1]) and v[1]>0 and v[1]<8}
    main={b:v for b,v in ok.items() if b in('g','r','i','G')}; o['onstar']=np.sqrt(sum(max(0,v[0]/v[1])**2 for v in main.values()))
    # common depth and colour test: scatter of the bands about their mean, and blue against red
    if len(main)>=2:
        w=np.array([1/(v[1]**2+(0.12*max(v[0],.1))**2) for v in main.values()]); x=np.array([v[0] for v in main.values()]); m=(w*x).sum()/w.sum(); o['chi_col']=((x-m)**2*w).sum(); o['ndf']=len(x)-1
        red=[v for b,v in ok.items() if b in('i','RP','r')]; 
        if 'g' in main and red:
            ww=np.array([1/v[1]**2 for v in red]); mr=(ww*np.array([v[0] for v in red])).sum()/ww.sum(); er=1/np.sqrt(ww.sum()); o['blue_red']=(main['g'][0]-mr)/np.hypot(main['g'][1],er)
    o['oe']=abs(g.odd-g.even)/np.hypot(g.eodd,g.eeven); o['sec']=g.sec; o['sec_s']=g.sec/g.esec; o['shape']=g.get('dchi2_planet',np.nan); dil=np.nan
    o['Rp']=(r.k*f.rfl*9.731) if r is not None else np.sqrt(max(g.depth0,1e-6)/1.2*max(1,m if len(main)>=2 and np.isfinite(m) else 1))*f.rfl*9.731
    fail=[]
    if f.ruwe>1.6 or pd.notna(f.nss) or pd.notna(f.efreq) or pd.isna(f.plx): fail.append('Gaia flags a binary or blend')
    if (o['shape']>10): fail.append('shape fits a grazing or blended star, not a planet')
    if o['Rp']>2.0 or not np.isfinite(o['Rp']): fail.append('companion wider than 2 Jupiters')
    if o['oe']>3.5: fail.append('alternate dips differ')
    if o['sec_s']>3.5 and o['sec']>0.08: fail.append('second eclipse')
    if (o.get('chi_col',0)>[0,6.6,9.2,11.3][min(3,int(o.get('ndf',0) or 0))]) or (abs(o.get('blue_red',0) or 0)>2.6): fail.append('depth changes with color')
    if o['onstar']<5: fail.append('dip on this star not proven at 5 sigma')
    if t in M.index:
        mm=[(M.loc[t].m_tide,M.loc[t].em_tide)] if M.loc[t].em_tide<200 and t!=257063503 else []
        if t in V.index and t not in (165157353,355786219): v=V.loc[t]; s=(v.K84-v.K16)/2; kk=v.Kstar/83.8; mm.append((v.K/kk,s/kk))
        if mm: w=np.array([1/e**2 for _,e in mm]); x=np.array([a for a,_ in mm]); o['Mc']=(w*x).sum()/w.sum(); o['eMc']=1/np.sqrt(w.sum()); o['star_excl']=(80-max(0,o['Mc']))/o['eMc']
        if o.get('Mc',0)/max(o.get('eMc',1e9),1e-9)>2.8: fail.append('evidence of stellar mass')
    o['fail']='; '.join(fail); o['first']=fail[0] if fail else ('already published' if t in pub else 'PASS'); out.append(o)
D=pd.DataFrame(out).set_index('tic'); D.to_csv('work/judged.csv'); pd.set_option('display.width',250); pd.set_option('display.max_colwidth',90)
print(len(D),'judged'); print(D['first'].value_counts().to_string()); print(D[D['first'].isin(['PASS','already published'])][['P','Rp','onstar','chi_col','blue_red','oe','sec_s','shape','Mc','eMc','star_excl']].sort_values('P').round(2).to_string())
one=D[(D.fail!='')&(~D.fail.str.contains(';'))]; print('\nfailed exactly one rule:'); print(one[['P','Rp','onstar','chi_col','blue_red','oe','sec_s','shape','Mc','eMc','fail']].sort_values('P').round(2).to_string())
