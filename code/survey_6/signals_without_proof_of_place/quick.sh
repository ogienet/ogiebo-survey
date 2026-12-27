#!/bin/bash
# only the second check (TESS images against every Gaia star nearby, Gaia and ZTF curves): quick.sh np13 skeptic28 tic tic ...
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; F=$1; S2=$2; shift 2; IDS="$*"; L=/home/claude/quick_$F.log; echo "start $(date +%T) $IDS" >> $L
cd /home/claude/$F; mkdir -p tpfb work/ztf; python3 /home/claude/mk6.py $F $IDS > work/mk.txt 2>&1 || { echo "tables failed" >> $L; exit 1; }
python3 prefetch.py $(python3 -c "import pandas as pd; print(*pd.read_csv('work/stageA_flag.csv').dr4)") > work/prefetch.txt 2>&1
cd /home/claude/$S2; mkdir -p out gaia ztf cut; python3 mk_targets.py $IDS > out/targets.txt 2>&1; cp targets_all.csv targets_ref.csv
bash step1b.sh > out/step1b.txt 2>&1; bash step1c.sh > out/step1c.txt 2>&1; echo "data $(date +%T)" >> $L; bash step2a.sh > out/step2a.txt 2>&1; bash step2b.sh > out/step2b.txt 2>&1; echo "second check done $(date +%T)" >> $L
