#!/bin/bash
# spectra + twin test + independent second check for new east stars
cd /home/claude/east; ID="$@"
python3 rvbatch.py $ID > work/rv_$1.txt 2>&1
python3 - $ID <<'P'
import sys,pandas as pd,shutil,os; sys.path.insert(0,'/home/claude/gbulk'); sys.path.insert(0,'/home/claude/east')
from fetch import cachename
F=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); G=pd.read_csv('work/gauntlet.csv').drop_duplicates('tic',keep='last').set_index('tic'); S='/home/claude/skeptic2/'
for nm in ('targets_all.csv','targets_ref.csv'):
    d=pd.read_csv(S+nm); n=[dict(tic=int(t),ra=F.loc[int(t)].ra,dec=F.loc[int(t)].dec,Tmag=F.loc[int(t)]['T'],gaia_dr4=int(F.loc[int(t)].dr4),period_d=G.loc[int(t)].P,epoch_btjd=G.loc[int(t)].t0,duration_h=round(24*F.loc[int(t)].dur,2)) for t in sys.argv[1:] if int(t) not in set(d.tic)]
    d=pd.concat([d,pd.DataFrame(n)],ignore_index=True) if n else d; d['gaia_dr4']=d.gaia_dr4.astype('int64'); d.to_csv(S+nm,index=False)
for t in sys.argv[1:]:
    a=cachename(int(F.loc[int(t)].dr4),'/home/claude/east/cache'); b=f'{S}gaia/{t}_EPOCH_PHOTOMETRY.dat'
    if os.path.exists(a) and not os.path.exists(b): shutil.copy(a,b)
P
cd /home/claude/skeptic2; nice -n 2 bash add.sh $ID > add_$1.log 2>&1
cd /home/claude; python3 twin2.py east $ID > east/work/twin_$1.txt 2>&1; echo LINEB_DONE
