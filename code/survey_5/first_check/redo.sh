#!/bin/bash
# batches again from the measuring step, with dips left out that are half covered or under strong scattered light. usage: redo.sh np7 np8 ...
echo 3 > /proc/self/autogroup; cd /home/claude; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for b in "$@"; do n=${b#np}; S2=skeptic$((2+2*n)); S3=skeptic$((3+2*n)); echo "redo $b $S2 $S3 $(date +%T)" >> redo.log
  mkdir -p $b/work/before_sky; cp -n $b/work/*.csv $b/work/final_*.pkl $b/work/final3_*.pkl $b/work/before_sky/ 2>/dev/null; rm -f $b/work/ephem_new.csv; touch batch_$b.log; bash batch6m.sh $b $S2 $S3
done
echo "done $* $(date +%T)" >> redo.log
