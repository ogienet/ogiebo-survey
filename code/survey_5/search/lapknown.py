"""signals of the ten laptop patches that pass every rule (lap/*.txt, printed by lap6.py there): earlier reports, own numbers, twin numbers in the TESS catalog"""
import glob,json,os,subprocess,sys,pandas as pd
from rows5 import known,tic_twins,own
D='/home/claude/s5/lap/'; seen=D+'seen.json'; S=json.load(open(seen)) if os.path.exists(seen) else {}
J={}
for f,k in (('/home/claude/night/repo/data_release_4/signals_102.csv','judged in Survey IV'),('/home/claude/night/repo/signals_set_aside.csv','set aside before'),('/home/claude/night/repo/published_signals.csv','published, met before')):
    for r in pd.read_csv(f).itertuples(): J.setdefault(str(int(r.tic)),k)
C='tic dr4 ra dec T P t0 durh depth field Rpj onstar'.split()
R=[dict(zip(C,l.split())) for f in sorted(glob.glob(D+'*.txt')) for l in open(f) if l.strip()]
for q in R:
    t=q['tic']
    if t in S: continue
    P=float(q['P']); d=known(tic=int(t),period=P,online=False); e=known(ra=float(q['ra']),dec=float(q['dec']),period=P,online=False)
    k=sorted({(x.source,str(x.name)[:24],None if pd.isna(x.period_d) else round(x.period_d,4),str(x.match)) for z in (d,e) for x in z.itertuples()})
    g=subprocess.run(['git','-C','/home/claude/skydex_wt','grep','-l','-w',t,'origin/main'],capture_output=True,text=True).stdout.split(); w=tic_twins(q['ra'],q['dec'],t)
    S[t]=dict(q,own=own.get(int(t),''),judged=J.get(t,''),known=k,skydex=g,twins=[x for x in w if str(x[0])!=t],self=[x for x in w if str(x[0])==t]); print(t,q['field'],round(P,5),'T',q['T'],'Rp',q['Rpj'],'on-star',q['onstar'],own.get(int(t),''),J.get(t,''),k,g,S[t]['self'],S[t]['twins'][:4],flush=True)
    json.dump(S,open(seen,'w'))
