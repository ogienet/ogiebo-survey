#!/bin/bash
# queue4.sh batch skepticA skepticB listfile waitlog waitword
cd /home/claude; while ! grep -q "$6" $5 2>/dev/null; do sleep 10; [ -e nb3/stop ] && exit; done
bash mkbatch.sh $1 $2 $3 > nb/mk_$1.out 2>&1; for d in np33 np32 np28 np29 np30 np31 np20 np21 np22 np23 np24 np25 np5 np6 np7 np8 np9 np10 np11 np12 np13 np14 np15 np16 np17 np18 np19; do cp -n $d/work/tmpl_*.npz $d/work/tmplset_*.txt $1/work/ 2>/dev/null; done
bash batch6.sh $1 $2 $3 $(cat $4) > nb/b_$1.out 2>&1
