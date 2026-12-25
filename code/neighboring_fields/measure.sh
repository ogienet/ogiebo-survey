#!/bin/bash
# precise fit -> one transit time per visit -> straight-line period -> refit -> every test again with measured noise -> tides + spectra
cd /home/claude/east; ID="$@"
python3 - $ID <<'P'
import sys,pandas as pd,os
g=pd.read_csv('work/gauntlet.csv').drop_duplicates('tic',keep='last').set_index('tic'); fn='work/ephem_all.csv'; old=pd.read_csv(fn) if os.path.exists(fn) else pd.DataFrame(columns=['tic','P','Tc'])
n=[dict(tic=int(t),P=g.loc[int(t)].P,Tc=g.loc[int(t)].t0) for t in sys.argv[1:] if int(t) not in set(old.tic)]; pd.concat([old,pd.DataFrame(n)],ignore_index=True).to_csv(fn,index=False)
P
python3 final_fit2.py $ID
SFX=_new python3 ephem2.py $ID
python3 - $ID <<'P'
import sys,pandas as pd,shutil
a=pd.read_csv('work/ephem_all.csv'); n=pd.read_csv('work/ephem_new.csv'); a=pd.concat([a[~a.tic.isin(n.tic)],n],ignore_index=True); a.to_csv('work/ephem_all.csv',index=False); f=pd.read_csv('work/final.csv'); f.to_csv('work/final_first.csv',index=False); f[~f.tic.isin(n.tic)].to_csv('work/final.csv',index=False)
P
python3 final_fit2.py $ID; python3 finaltests.py $ID; python3 shapetest.py; python3 masses.py $ID; echo MEASURED
