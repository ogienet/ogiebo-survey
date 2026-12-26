#!/bin/bash
# full checks of a batch: batch6.sh np6 skeptic14 skeptic15 tic tic ...
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; F=$1; S2=$2; S3=$3; shift 3; IDS="$*"; L=/home/claude/batch_$F.log; echo "start $(date +%T) $IDS" > $L
cd /home/claude/$F; mkdir -p tpfb work/ztf; python3 /home/claude/mk6.py $F $IDS > work/mk.txt 2>&1 || { echo "tables failed" >> $L; exit 1; }
have(){ python3 -c "import pandas as pd,os,sys; f='work/$1'; d=set(pd.read_csv(f).tic) if os.path.exists(f) else set(); print(*[t for t in map(int,sys.argv[1:]) if t not in d])" $IDS; }
for t in $IDS; do [ -e work/rvs_$t.zip ] || python3 rvget.py $t >> work/rvget.log 2>&1; done
A=$(have rvs_results.csv); [ -n "$A" ] && python3 rvbatch.py $A >> work/rv_all.txt 2>&1; B=$(have twin2.csv); [ -n "$B" ] && python3 twin2_last2.py np $B >> work/twin.txt 2>&1; echo "spectra $(date +%T)" >> $L
cd /home/claude/$S2; mkdir -p out gaia ztf cut; python3 mk_targets.py $IDS > out/targets.txt 2>&1; cp targets_all.csv targets_ref.csv
(cd /home/claude/$F; python3 -u get15.py > work/get15.txt 2>&1; echo "images 15 $(date +%T)" >> $L) &
bash step1b.sh > out/step1b.txt 2>&1; bash step1c.sh > out/step1c.txt 2>&1; echo "data $(date +%T)" >> $L; bash step2a.sh > out/step2a.txt 2>&1; echo "second a $(date +%T)" >> $L; bash step2b.sh > out/step2b.txt 2>&1; echo "second b $(date +%T)" >> $L; wait
cd /home/claude/$F; timeout 900 python3 -u get15.py > work/get15b.txt 2>&1
python3 - $F $S2 <<'P'
# start our own fits from the period that the second check found with all sectors (our transit times are then measured independently)
import sys,os,pandas as pd; F,S=sys.argv[1:3]; p=f'/home/claude/{F}/work/'; g=pd.read_csv(p+('gauntlet_search.csv' if os.path.exists(p+'gauntlet_search.csv') else 'gauntlet.csv')); g.to_csv(p+'gauntlet_search.csv',index=False); s=pd.read_csv(f'/home/claude/{S}/targets_ref.csv').set_index('tic')
g['P']=[float(s.period_d[t]) if t in s.index else q for t,q in zip(g.tic,g.P)]; g['t0']=[float(s.epoch_btjd[t]) if t in s.index else q for t,q in zip(g.tic,g.t0)]; g.to_csv(p+'gauntlet.csv',index=False)
P
[ -L tpf ] || { rmdir tpf 2>/dev/null; ln -s tpfb tpf; }; bash measure17.sh > work/measure.txt 2>&1; echo "measured $(date +%T)" >> $L; bash final17.sh > work/final17.txt 2>&1; echo "final fit $(date +%T) $(wc -l < work/final3.csv) lines" >> $L
python3 - $F $S2 $S3 <<'P'
import sys; sys.path.insert(0,'/home/claude/'+sys.argv[1]); from rvk2 import *; import pandas as pd, os, sys
F,dir2,dir3=sys.argv[1:4]; T=pd.read_csv(f'/home/claude/{dir2}/targets_all.csv',dtype={'gaia_dr4':'int64'}); O=f'/home/claude/{dir3}/data/'
for r in T.itertuples():
    d=gaia_product(int(r.gaia_dr4),'EPOCH_PARAMETERS_RVS_SINGLE'); d.to_csv(f'{O}{r.tic}_EPOCH_PARAMETERS_RVS_SINGLE.dat',index=False)
    p=f'{O}rvs_{r.tic}.zip'
    if not os.path.exists(p): os.symlink(f'/home/claude/{F}/work/rvs_{r.tic}.zip',p)
P
cd /home/claude/$S3; mkdir -p data; export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/home/claude/$S3/code SKSET=n DUST=min
python3 code/wide.py > data/wide.out 2>&1; python3 code/nbcol.py > data/nbcol.out 2>&1; python3 code/extract.py > data/extract.log 2>&1; python3 code/secqa.py > data/secqa.out 2>&1
python3 -c "
import pandas as pd; d=pd.read_csv('data/secqa.csv'); b=d[(d.rms>.02)|(d.dx.abs()>.35)|(d.dy.abs()>.35)|(d.ngood<200)][['tic','sec']].astype(int); b['why']='off the light-sensitive pixels'; b.to_csv('data/badsec.csv',index=False); print(b.to_string())" > data/badsec.out 2>&1
echo "third prepared $(date +%T)" >> $L; bash chain_n.sh > data/chain.stdout 2>&1; echo "third done $(date +%T)" >> $L; grep FAIL data/chain.stdout >> $L
