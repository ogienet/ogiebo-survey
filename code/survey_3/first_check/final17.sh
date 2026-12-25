#!/bin/bash
# final fit with the second check's photometry and our own periods, the two mass tests' tide part, in two halves
cd /home/claude/n17; export PYTHONPATH=/home/claude/n17 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MYEPH=1
IDS=$(python3 -c "import pandas as pd;print(*pd.read_csv('work/stageA_flag.csv').tic)"); A=$(echo $IDS | tr ' ' '\n' | awk 'NR%2==1' | tr '\n' ' '); B=$(echo $IDS | tr ' ' '\n' | awk 'NR%2==0' | tr '\n' ' ')
rm -f work/f3a.csv work/f3b.csv
FIN=work/f3a.csv python3 final_fit3n.py n17 $A > work/f3a.txt 2>&1 & FIN=work/f3b.csv python3 final_fit3n.py n17 $B > work/f3b.txt 2>&1 & wait
python3 -c "
import pandas as pd; d=pd.concat([pd.read_csv('work/f3a.csv'),pd.read_csv('work/f3b.csv')]); d.to_csv('work/final3.csv',index=False); print(len(d),'stars in final3')"
grep -v "^ " work/f3a.txt work/f3b.txt | cut -d: -f2- | cut -c1-420; echo "FINAL3 $(date +%T)"
python3 remass_last2.py n17 $IDS 2>&1 | cut -c1-300; echo "REMASS $(date +%T)"
