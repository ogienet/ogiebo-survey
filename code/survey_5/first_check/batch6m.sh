#!/bin/bash
# the later part of batch6.sh (measurements, final fit, third check): batch6m.sh np6 skeptic14 skeptic15
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; F=$1; S2=$2; S3=$3; L=/home/claude/batch_$F.log
cd /home/claude/$F; timeout 900 python3 -u get15.py > work/get15b.txt 2>&1
python3 - $F $S2 <<'P'
# start our own fits from the period that the second check found with all sectors (our transit times are then measured independently)
import sys,os,pandas as pd; F,S=sys.argv[1:3]; p=f'/home/claude/{F}/work/'; g=pd.read_csv(p+('gauntlet_search.csv' if os.path.exists(p+'gauntlet_search.csv') else 'gauntlet.csv')); g.to_csv(p+'gauntlet_search.csv',index=False); s=pd.read_csv(f'/home/claude/{S}/targets_ref.csv').set_index('tic')
g['P']=[float(s.period_d[t]) if t in s.index else q for t,q in zip(g.tic,g.P)]; g['t0']=[float(s.epoch_btjd[t]) if t in s.index else q for t,q in zip(g.tic,g.t0)]; g.to_csv(p+'gauntlet.csv',index=False)
P
rm -f work/ephem_new.csv; bash measure17.sh > work/measure.txt 2>&1; echo "measured $(date +%T)" >> $L; bash final17.sh > work/final17.txt 2>&1; echo "final fit $(date +%T) $(wc -l < work/final3.csv) lines" >> $L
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
