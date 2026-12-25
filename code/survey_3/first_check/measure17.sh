#!/bin/bash
# precise fit -> one transit time per sector -> straight-line period -> refit -> every test again -> tides (measure.sh of the earlier fields, on two cores)
cd /home/claude/n17; export PYTHONPATH=/home/claude/n17 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
IDS=$(python3 -c "import pandas as pd;print(*pd.read_csv('work/stageA_flag.csv').tic)"); A=$(echo $IDS | tr ' ' '\n' | awk 'NR%2==1' | tr '\n' ' '); B=$(echo $IDS | tr ' ' '\n' | awk 'NR%2==0' | tr '\n' ' ')
python3 ztfconv.py
python3 -c "
import pandas as pd; g=pd.read_csv('work/gauntlet.csv'); g.rename(columns={'t0':'Tc'})[['tic','P','Tc']].to_csv('work/ephem_all.csv',index=False)"
fit(){ rm -f work/final_a.csv work/final_b.csv; OUTCSV=work/final_a.csv python3 final_fit2.py $A > work/fit_a.txt 2>&1 & OUTCSV=work/final_b.csv python3 final_fit2.py $B > work/fit_b.txt 2>&1 & wait; python3 -c "
import pandas as pd; pd.concat([pd.read_csv('work/final_a.csv'),pd.read_csv('work/final_b.csv')]).to_csv('work/final.csv',index=False)"; }
fit; echo "fit 1 $(date +%T)"; cat work/fit_a.txt work/fit_b.txt | grep -v "^ "
SFX=_new python3 ephem2.py $IDS
python3 - <<'P'
import pandas as pd
a=pd.read_csv('work/ephem_all.csv'); n=pd.read_csv('work/ephem_new.csv'); a=pd.concat([a[~a.tic.isin(n.tic)],n],ignore_index=True); a.to_csv('work/ephem_all.csv',index=False); pd.read_csv('work/final.csv').to_csv('work/final_first.csv',index=False)
P
fit; echo "fit 2 $(date +%T)"; cat work/fit_a.txt work/fit_b.txt | grep -v "^ "
python3 finaltests.py $IDS; echo "tests $(date +%T)"; python3 shapetest.py; echo "shape $(date +%T)"; python3 masses.py $IDS; echo "MEASURED $(date +%T)"
