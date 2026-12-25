#!/bin/sh
cd /home/claude/skeptic3; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; N="nice -n 5 python3 code16"
L=data_e/chain_f.log; : > $L
export SKSET=e O=data_e
$N/extract.py 29289821 > $O/extract_b.log 2>&1 || echo FAIL extract >> $L
python3 - <<'P'
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *
s=pd.read_csv(O+'share.csv').set_index('tic'); S=np.load(O+'29289821_ap.npy',allow_pickle=True); c=np.median([x['cfC'] for x in S],axis=0); s.loc[29289821,['c10','c15','c30']]=[c[0],c[1],c[4]]; s.to_csv(O+'share.csv'); print(s.round(3))
P
$N/aper.py 29289821 > $O/aper_b.out 2>&1 || echo FAIL aper >> $L
$N/diffim.py 29289821 > $O/diffim_b.out 2>&1 || echo FAIL diffim >> $L
for s in color pairs joint second cover small twin3; do echo "e $s $(date +%T)" >> $L; $N/$s.py > $O/$s.out 2>&1 || echo "FAIL e $s" >> $L; done
unset SKSET; O=data16
for s in pairs joint second cover small twin3; do echo "16 $s $(date +%T)" >> $L; $N/$s.py > $O/$s.out 2>&1 || echo "FAIL 16 $s" >> $L; done
export SKSET=7 O=data7
for s in pairs joint second cover small twin3; do echo "7 $s $(date +%T)" >> $L; $N/$s.py > $O/$s.out 2>&1 || echo "FAIL 7 $s" >> $L; done
echo "done $(date +%T)" >> $L
