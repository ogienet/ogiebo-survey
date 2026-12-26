#!/bin/bash
# second lane: the two largest patches, searched beside the first lane; a finished list is moved into work/ before the first lane reaches it
cd /home/claude/s5
for sc in s0046-cam1 s0026-cam1; do s=${sc%-*}; o=work2/$sc
 { [ -f work/$sc.done ] || [ -f work/$sc.csv.part ]; } && continue
 st=$(date +%s)
 python3 ../pget.py mast/hlsp/tglc/$s/hlsp_tglc_tess_ffi_${sc}_tess_v1_bulk-dl.tar.gz 8 2>>work2/err.log | ../gunz 2>>work2/err.log | ./search5 $o.csv.part /dev/null ../data/known_tics.txt 13.3 15.4 2.2 10 9 2 2>$o.log
 if [ -s $o.csv.part ] && [ ! -f work/$sc.csv.part ] && [ ! -f work/$sc.done ]; then mv $o.csv.part work/$sc.csv; cp $o.log work/$sc.log; cp $o.log work/$sc.done; echo "$sc $(( $(date +%s)-st )) s $(cat $o.log) (second lane)" >> work/log.txt; fi
done
echo "second lane done $(date +%T)" >> work2/lane.log
