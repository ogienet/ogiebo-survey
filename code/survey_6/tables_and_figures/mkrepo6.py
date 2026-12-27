"""Data Release 6 in the repository's folders: /home/claude/p6/repo6 gets every new or changed file (tables, light curves, figures; code by mkcode6.py). Run mkdr6.py first."""
import pandas as pd,numpy as np,shutil,os,glob,sys,json; sys.path.insert(0,'/home/claude/p6'); os.chdir('/home/claude/p6')
R='/home/claude/night/repo/'; O='/home/claude/p6/repo6/'; shutil.rmtree(O,ignore_errors=True)
for d in ('data_release_6','light_curves','figures'): os.makedirs(O+d)
rd=lambda p:pd.read_csv(p,dtype=str,keep_default_na=False)
import mk5 as M; from nums6 import SL,UN,GAP; N=len(M.ORDER); a0,a1=min(M.NUM.values()),max(M.NUM.values()); g6=GAP or {}
a=rd(R+'candidates.csv'); a=a[a.data_release!='6']; b=rd(f'dr6/candidates_{a0}_{a1}.csv'); assert list(a.columns)==list(b.columns); c=pd.concat([a,b],ignore_index=True); assert len(c)==114+N and c.tic.nunique()==114+N; c.to_csv(O+'candidates.csv',index=False); print('candidates',len(c))
KN='https://doi.org/10.5281/zenodo.25672450'; claimed=set(pd.read_csv('/home/claude/night/chk/hub3/board/claimed.csv').tic.astype(int)); fld=lambda f:f'sector {f.split("-")[0]} camera {f.split("-")[1]}' if f and f!='0-0' else ''
REJ={127505862:'the light is lost 8.5 arcsec from the star',376917813:'the light is lost 6.5 arcsec from the star',399444027:'the light is lost 33 arcsec from the star',433877514:'the light is lost 24 arcsec from the star',417663274:'two of every three expected dips are missing'}
PUB={198417417:'Lastovka et al. 2026, as a false positive',235684964:'TESS Object of Interest TOI-5666.01',1718010948:'TESS Object of Interest TOI-4057.01, on a brighter star 2.8 arcsec away',219788793:'Lastovka et al. 2026',311233691:'Lastovka et al. 2026',224608257:'jonathanbreitg 2026',185337274:'Binnenfeld et al. 2026 (Gaia DR4)',240616468:'Binnenfeld et al. 2026 (Gaia DR4), with a period of 1.9665 days'}; PUB.update({t:'Knowles 2026' for t in (328815057,359587976)})
OWN={353778520:'Ogiebo-90',230027651:'judged before in the first paper or the second',1978857393:'judged before in the first paper or the second',336389250:'open in the second paper'}
def result(t,odds=True):
    if t in M.NAME: return M.NAME[t],''
    if t in PUB: return 'published',PUB[t]
    if t in claimed: return 'published','the star is on the list of Knowles 2026'
    if t in OWN: return ('found again',OWN[t])
    if t in REJ: return 'rejected',REJ[t]
    if t==337417698: return 'open','two nearly equal stars 0.3 arcsec apart'
    return 'open','planet odds below the bar'
L={}
for f in glob.glob('/home/claude/s6/*.txt')+['/home/claude/s6/all31.txt']:
    for l in open(f):
        v=l.split()
        if len(v)>=12 and v[0].isdigit() and v[1].isdigit() and len(v[1])>12 and '-' in v[9]: L[int(v[0])]=v
for l in ('252842756 442731589723653120 51.104374 51.482990 13.391 3.979812 1794.192052 3.560 0.008061 18-2 1.70 12.5','305563539 2197626811363941504 315.298766 65.299782 14.398 3.487337 1741.021868 3.748 0.006862 16-2 1.66 9.0','1978857393 2186902793426032640 305.941778 56.129466 14.899 2.092908 1683.577178 2.765 0.009502 15-2 1.61 6.3'): v=l.split(); L[int(v[0])]=v
# second look: 18 signals
from nums6 import SLODDS; S=[]
for t in SL['published']+SL['otherperiod']+SL['own']+list(SL['fresh']):
    v=L[t]; o=SLODDS.get(t,('','')); r,n=result(t); S.append(dict(tic=t,field=fld(v[9]),ra_deg=round(float(v[2]),6),dec_deg=round(float(v[3]),6),tess_mag=v[4],period_d=round(float(v[5]),6),first_depth_pct=round(100*float(v[8]),3),first_radius_rjup=v[10],dip_on_star_sigma=v[11],planet_odds_pct=o[0],planet_odds_cautious_pct=o[1],result=r,note=n))
S=pd.DataFrame(S).sort_values('tic'); assert len(S)==SL['left']==S.tic.nunique(),(len(S),SL['left']); S.to_csv(O+'data_release_6/signals_second_look.csv',index=False); print('second look',S.result.str.replace(r'Ogiebo-\d+','candidate',regex=True).value_counts().to_dict())
# signals without proof of their place: 163 with odds
q=[]; 
for l in open('unproven_laptop.csv'): v=l.strip().split(','); q.append((int(v[0]),v[1],float(v[2]),float(v[3]),float(v[4]),float(v[5]),float(v[6]),v[7],v[8],v[9]))
C={int(l.split()[0]):l.split() for f in ('cu_rows.txt','cu7_rows.txt') for l in open('/home/claude/s6/'+f) if l.strip()}
for l in open('unproven_cloud.csv'): v=l.strip().split(','); w=C[int(v[0])]; q.append((int(v[0]),w[-1],float(w[2]),float(w[3]),float(w[4]),float(w[5]),100*float(w[-4]),v[1],v[2],v[3]))
U=pd.DataFrame([dict(tic=t,field=fld(f),ra_deg=ra,dec_deg=de,tess_mag=m,period_d=P,first_depth_pct=round(dp,3),first_radius_rjup=rp,planet_odds_pct=min(99.9,float(o)),planet_odds_cautious_pct=min(99.9,float(k)),result=result(t)[0],note=result(t)[1]) for t,f,ra,de,m,P,dp,o,k,rp in q]).sort_values('tic'); assert len(U)==UN['odds']==U.tic.nunique(); U.to_csv(O+'data_release_6/signals_without_proof_of_place.csv',index=False); print('without proof',U.result.str.replace(r'Ogiebo-\d+','candidate',regex=True).value_counts().to_dict())
if g6.get('fields'): pd.DataFrame(g6['fields']).to_csv(O+'data_release_6/fields_searched.csv',index=False)
if g6.get('signals'): pd.DataFrame(g6['signals']).to_csv(O+'data_release_6/signals_last_gap.csv',index=False)
# published first by others
SRC={'Lastovka':'https://arxiv.org/abs/2610.28518','TESS Object':'https://exofop.ipac.caltech.edu/tess/','jonathan':'https://www.lesswrong.com/posts/kdybMpcFJ5iwCDJsd/how-i-discovered-an-exoplanet-and-the-science-apocalypse','Binnenfeld':'https://arxiv.org/abs/2612.03385','Knowles':KN}
p=rd(R+'published_signals.csv'); P={**{int(r.tic):float(r.period_d) for r in S.itertuples()},**{int(r.tic):float(r.period_d) for r in U.itertuples()}}; new=[]; fin={198417417:8.48878,1718010948:2.40769,328815057:4.13121,235684964:5.46839}
for t,w in PUB.items():
    who=w.split(',')[0].replace('TESS Object of Interest TOI-5666.01','TESS Object of Interest').replace('TESS Object of Interest TOI-4057.01','TESS Object of Interest'); src=[v for k,v in SRC.items() if w.startswith(k)][0]; note={198417417:'listed as a false positive',235684964:'TOI-5666.01',1718010948:'TOI-4057.01, on a brighter star 2.8 arcsec away',240616468:'published period 1.9665 days'}.get(t,'')
    new.append(dict(tic=str(t),our_period_d=f'{fin.get(t,P[t]):.6f}',passed_our_tests='yes' if t==328815057 else 'automatic round only',same_star='no' if t==1718010948 else 'yes',published_by=who,source=src,note=note))
new+=g6.get('published',[]); nn=[r for r in new if r['tic'] not in set(p.tic)]; pd.DataFrame(new).drop(columns=['same_star']).to_csv(O+'data_release_6/published_signals_found_again.csv',index=False); nn.append(dict(tic='180607750',our_period_d='4.876972',passed_our_tests='automatic round only',same_star='yes',published_by='Knowles 2026',source=KN,note='from the repeated tests of Survey IV')); Pn=pd.concat([p,pd.DataFrame(nn)],ignore_index=True)[list(p.columns)]; Pn.to_csv(O+'published_signals.csv',index=False); print('published',len(p),'+',len(nn),'=',len(Pn),'| same star',int((Pn.same_star=='yes').sum()),'| again',len(new))
# set aside
x=rd(R+'signals_set_aside.csv'); y=[(127505862,1.77876,'Rejected','The light is lost 8.5 arcseconds from the star.'),(376917813,5.38081,'Rejected','The light is lost 6.5 arcseconds from the star, where Gaia sees no other star that could cause the dip.'),(399444027,2.07151,'Rejected','The light is lost 33 arcseconds from the star.'),(433877514,1.49044,'Rejected','The light is lost 24 arcseconds from the star.'),(417663274,1.54462,'Rejected','Two of every three expected dips are missing, and the depth differs from sector to sector.'),(337417698,2.92667,'Open','Two stars of nearly equal brightness lie 0.3 arcseconds apart, with the same motion. We cannot tell which one dims.'),(198417417,8.48878,'Published','Lastovka et al. 2026 list it as a false positive.'),(235684964,5.46839,'Published','TOI-5666.01.'),(1718010948,2.40769,'Published','TOI-4057.01, on a brighter star 2.8 arcseconds away.'),(328815057,4.13121,'Published','Knowles 2026. It passed our full tests too.')]+g6.get('set_aside',[])
y=pd.DataFrame([dict(tic=str(t),period_d=f'{P_:.5f}',status=s,reason=w) for t,P_,s,w in y])[list(x.columns)]; X=pd.concat([x[~x.tic.isin(y.tic)],y],ignore_index=True); assert X.tic.nunique()==len(X); X.to_csv(O+'signals_set_aside.csv',index=False); print('set aside',len(x),'->',len(X),'(replaced',int(x.tic.isin(y.tic).sum()),')')
for f in glob.glob('dr6/*.csv'): shutil.copy(f,O+'data_release_6/')
for f in glob.glob('dr6_lc/*.csv.gz'): shutil.copy(f,O+'light_curves/')
shutil.copy('fig2.png',O+'figures/survey_6_figure1_sky_and_sizes.png'); shutil.copy('fig1a.png',O+'figures/survey_6_figure2_transits.png')
print(sorted(os.listdir(O+'data_release_6')),os.listdir(O+'light_curves'))
