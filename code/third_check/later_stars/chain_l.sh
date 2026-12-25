#!/bin/bash
# 73487492 again with its companion's proper share of light; 236960962 neighbour fit restricted; then the hidden-star chain (both dust values)
cd /home/claude/skeptic3; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SKSET=f PYTHONDONTWRITEBYTECODE=1; O=data_f; N="nice -n 5 python3 code16"; L=$O/chain_l.log; : > $L
$N/extract.py 73487492 > $O/extract_b.log 2>&1 || echo FAIL extract >> $L
python3 - <<'P'
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *
s=pd.read_csv(O+'share.csv').set_index('tic'); S=np.load(O+'73487492_ap.npy',allow_pickle=True); c=np.median([x['cfC'] for x in S],axis=0); s.loc[73487492,['c10','c15','c30']]=[c[0],c[1],c[4]]; s.to_csv(O+'share.csv'); print(s.round(3))
P
echo "aper $(date +%T)" >> $L; $N/aper.py 73487492 > $O/aper_b.out 2>&1; $N/diffim.py 73487492 > $O/diffim_b.out 2>&1; NEAR_SEP=25 NEAR_F=0.05 $N/diffim.py 236960962 > $O/diffim_c.out 2>&1
for s in single2 color pairs timing pairs_t; do echo "$s $(date +%T)" >> $L; $N/$s.py > $O/$s.out 2>&1 || echo "FAIL $s" >> $L; done
code16/chain_k.sh; echo "done $(date +%T)" >> $L
