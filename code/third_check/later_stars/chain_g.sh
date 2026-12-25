#!/bin/bash
# timing-aware Gaia depths, then the hidden-star chain again for all three sets
cd /home/claude/skeptic3; export PYTHONDONTWRITEBYTECODE=1; L=data_e/chain_g.log; : > $L
for s in e 16 7; do d=data_e; export SKSET=e; [ $s = 16 ] && { d=data16; unset SKSET; }; [ $s = 7 ] && { d=data7; export SKSET=7; }
  mkdir -p $d/v2; cp $d/joint.csv $d/second_hidden.csv $d/base.csv $d/twin3.csv $d/cover.csv $d/pairs.csv $d/v2/ 2>/dev/null
  for x in timing pairs_t joint second cover small twin3; do echo "$s $x $(date +%T)" >> $L; nice -n 5 python3 code16/$x.py > $d/$x.out 2>&1 || echo "FAIL $s $x" >> $L; done
done; echo "done $(date +%T)" >> $L
