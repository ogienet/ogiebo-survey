"""Data Release 5 in the repository's folders: /home/claude/v5/repo5 gets every new or changed file (tables; code and figures are copied by mkcode5.sh)"""
import pandas as pd,shutil,os,glob,re,json,sys; sys.path.insert(0,'/home/claude/v5'); os.chdir('/home/claude/v5')
R='/home/claude/night/repo/'; S6='/home/claude/night/stage6/'; O='/home/claude/v5/repo5/'; shutil.rmtree(O,ignore_errors=True)
for d in ('data_release_5','data_release_4','data_release_1','light_curves','figures'): os.makedirs(O+d,exist_ok=True)
rd=lambda p:pd.read_csv(p,dtype=str,keep_default_na=False)
import mk5 as M; from cred5 import C as CR; from reason5 import RE; J=json.load(open('round.json')); N=len(M.ORDER); a0,a1=min(M.NUM.values()),max(M.NUM.values())
for f in ('data_release_4/candidates_57_82.csv','data_release_4/second_check_by_sector.csv','data_release_1/second_check_by_sector.csv','light_curves/ogiebo_60_tic341873250.csv.gz'): shutil.copy(S6+f,O+f)
a=rd(S6+'candidates.csv'); b=rd(f'dr5/candidates_{a0}_{a1}.csv'); assert list(a.columns)==list(b.columns); c=pd.concat([a,b],ignore_index=True); assert len(c)==81+N and c.tic.nunique()==81+N; c.to_csv(O+'candidates.csv',index=False)
# fields
import counts5 as C5; F=C5.F; r=[]
for f in sorted(F): d=F[f]; r.append({'field':f'sector {int(f[1:5])} camera {f[-1]}','part_of_the_survey_that_searched_it_first':C5.part(f),'light_curves_searched':d['searched'],'stars_checked':d['stars'],'signals_passing_light_curve_cuts':d['passed'],'already_listed':d['listed'],'judged_before':d['old'],'unlisted_signals':d['new']})
r=pd.DataFrame(r); assert len(r)==42,len(r); r.to_csv(O+'data_release_5/fields_searched.csv',index=False); print('fields',len(r),int(r.light_curves_searched.sum()))
# every signal of the automatic round
rc=json.load(open('/home/claude/s5/rows5_seen.json')); rl=json.load(open('/home/claude/s5/lap/seen.json')); OD=pd.read_csv('odds.csv').drop_duplicates('tic',keep='last').set_index('tic'); fin=pd.concat([pd.read_csv(f'/home/claude/{b_}/work/final3.csv') for b_ in M.BASES]).drop_duplicates('tic',keep='last').set_index('tic')
sys.path.insert(0,'/home/claude/s5'); rows=[]
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from rows5 import r as RC
RC=RC.drop_duplicates('tic',keep='last').set_index('tic')
OG={290082493:74,431425445:65,379632242:62,427588058:59,358825071:75,407572708:64,428776001:70,428773526:72,325056068:79,249674160:76}
for t,w in J['W'].items():
    k=int(t)
    if t in rl: q=rl[t]; g=lambda n:float(q[n]); P,ra,de,mag,rp,on,fld=g('P'),g('ra'),g('dec'),g('T'),g('Rpj'),g('onstar'),q['field']; dep=g('depth'); fld=f"sector {fld.split('-')[0]} camera {fld.split('-')[1]}"
    else: q=RC.loc[k]; P,ra,de,mag,rp,on,dep=q.P,q.ra,q.dec,q['T'],q.Rpj,q.onstar,q.depth0 if 'depth0' in q else float('nan'); fld=f"sector {int(q.field[1:5])} camera {q.field[-1]}"
    if k in M.NAME: st,why=M.NAME[k],''
    elif k in OG: st,why=f'Ogiebo-{OG[k]}','found again'
    elif w=='judged': st,why='judged before','in the second paper'
    elif k in RE: st,why=RE[k][0].lower(),RE[k][1]
    elif w=='known': st,why='published',''
    else: st,why='open','planet odds below the bar' if k in OD.index else 'no odds: no TESS sector gives a usable share of the light for the star'
    if k in CR and k not in M.NAME: st='published'
    rows.append(dict(tic=k,field=fld,ra_deg=round(ra,6),dec_deg=round(de,6),tess_mag=round(mag,3),period_d=round(P,6),first_depth_pct=round(100*dep,3) if dep==dep and dep<.2 else '',first_radius_rjup=round(rp,2),dip_on_star_sigma=round(on,1),planet_odds_pct=min(99.9,round(100*OD.planet[k],1)) if k in OD.index else '',planet_odds_cautious_pct=min(99.9,round(100*OD.cautious[k],1)) if k in OD.index else '',result=st,note=why))
s=pd.DataFrame(rows).sort_values('tic'); s.to_csv(O+f'data_release_5/signals_{len(s)}.csv',index=False); print('signals',len(s),s.result.str.replace(r'Ogiebo-\d+','candidate',regex=True).value_counts().to_dict())
# published first by others
WHO={'Aggarwal':'Aggarwal 2026','Kim a':'Kim 2026a','Kim b':'Kim 2026b','dhillonv10':'dhillonv10 2026 (SkyDex)','Crockett':'Crockett 2026','Daniel':'Daniel 2026','jonathanbreitg':'jonathanbreitg 2026 (LessWrong)','Gaia':'Binnenfeld et al. 2026 (Gaia DR4)','Salinas':'Salinas et al. 2025; Lafarga et al. 2026','TOI':'TESS Object of Interest','Kostov EB':'Kostov et al. 2025 (eclipsing binary)','Lastovka':'Lastovka et al. 2026','Benoit':'Benoit 2026','Didh':'Didh 2026 (Planet Hunters TESS forum)'}
SRC={'jonathanbreitg':'https://www.lesswrong.com/posts/kdybMpcFJ5iwCDJsd/how-i-discovered-an-exoplanet-and-the-science-apocalypse','Gaia':'https://arxiv.org/abs/2612.03385','Salinas':'https://arxiv.org/abs/2502.07542','TOI':'https://exofop.ipac.caltech.edu/tess/','Kostov EB':'https://arxiv.org/abs/2506.05631','Lastovka':'https://arxiv.org/abs/2610.28518','Didh':'https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2110/4203176'}
BEN={401320412:'https://doi.org/10.5281/zenodo.24342152',21015230:'https://doi.org/10.5281/zenodo.24620999'}
_t=pd.read_csv('tests5.csv').drop_duplicates('tic',keep='last'); PASS=set(_t[_t.FAIL.isna()|(_t.FAIL=='')].tic.astype(int)); p=rd(R+'published_signals.csv'); new=[]; again=[]
for k,(g,src,per) in CR.items():
    if str(k) not in J['W']: continue
    P=float(s.set_index('tic').period_d[k]); u=BEN.get(k) or SRC.get(g) or src; note=(src+'. ' if g in('Gaia','TOI') else '')+('' if per is None or abs(per/P-1)<.01 else f'published period {per} days'); note=note.strip()
    pas='yes' if k in PASS else 'automatic round only'; row=dict(tic=str(k),our_period_d=f'{P:.6f}',passed_our_tests=pas,same_star='yes',published_by=WHO[g],source=u,note=note); again.append(row)
    if str(k) not in set(p.tic): new.append(row)
pd.DataFrame(again).drop(columns=['same_star']).to_csv(O+'data_release_5/published_signals_found_again.csv',index=False); Pn=pd.concat([p,pd.DataFrame(new)],ignore_index=True)[list(p.columns)]; Pn.to_csv(O+'published_signals.csv',index=False); print('published',len(p),'+',len(new),'=',len(Pn),'same star',int((Pn.same_star=='yes').sum()))
# set aside
x=rd(R+'signals_set_aside.csv'); y=pd.DataFrame([dict(tic=str(k),period_d=f'{fin.P[k]:.5f}',status=v[0],reason=v[1].replace('Passes every test here.','Passes every test of the Ogiebo Survey V.')) for k,v in RE.items() if k in fin.index])[list(x.columns)]; X=pd.concat([x[~x.tic.isin(y.tic)],y],ignore_index=True); assert X.tic.nunique()==len(X); X.to_csv(O+'signals_set_aside.csv',index=False); print('set aside',len(x),'->',len(X))
for f in glob.glob('dr5/*.csv'): shutil.copy(f,O+'data_release_5/')
for f in glob.glob('dr5_lc/*.csv.gz'): shutil.copy(f,O+'light_curves/')
print(sorted(os.listdir(O+'data_release_5')),len(os.listdir(O+'light_curves')))
