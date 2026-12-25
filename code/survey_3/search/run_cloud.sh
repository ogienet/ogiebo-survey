#!/bin/bash
# cloud share of the northern fields: same search as on the laptop
cd /home/claude/north; set -o pipefail
ulimit -c 0
for sc in "$@"; do s=${sc%-*}; c=${sc#*-}; o=work/$s-$c
 [ -f $o.done ] && continue
 st=$(date +%s)
 python3 ../pget.py mast/hlsp/tglc/$s/hlsp_tglc_tess_ffi_$s-${c}_tess_v1_bulk-dl.tar.gz 12 2>>work/err.log | ../gunz 2>>work/err.log | ../search2 $o.csv /dev/null data/known_tics.txt 13.3 15.4 0.45 2.2 8.5 2 2>>work/log.txt && touch $o.done
 echo "$sc $(( $(date +%s)-st )) s $(date +%T)" >> work/log.txt
done
echo ALLDONE >> work/log.txt
