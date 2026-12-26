#!/bin/bash
# long-year search (2.2 to 10 days) of one or more fields, streamed from MAST's public bucket; nothing but the result list is kept
cd /home/claude/s5
for sc in "$@"; do s=${sc%-*}; o=work/$sc
 [ -f $o.done ] && continue
 st=$(date +%s)
 python3 ../pget.py mast/hlsp/tglc/$s/hlsp_tglc_tess_ffi_${sc}_tess_v1_bulk-dl.tar.gz 8 2>>work/err.log | ../gunz 2>>work/err.log | ./search5 $o.csv.part /dev/null ../data/known_tics.txt 13.3 15.4 2.2 10 9 2 2>$o.log && mv $o.csv.part $o.csv && cp $o.log $o.done
 echo "$sc $(( $(date +%s)-st )) s $(cat $o.log)" >> work/log.txt
done
echo ALLDONE >> work/log.txt
