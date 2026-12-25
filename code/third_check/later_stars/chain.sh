#!/bin/sh
# runs one process at a time after the aperture and difference-image tests are finished
cd /home/claude/skeptic3; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while pgrep -f code16/aper.py >/dev/null || pgrep -f code16/diffim.py >/dev/null; do sleep 2; done
nice -n 10 python3 code16/color.py > data16/color.log 2>&1
nice -n 10 python3 code16/rv.py > data16/rv.log 2>&1
nice -n 10 python3 code16/joint.py > data16/joint.log 2>&1
nice -n 10 python3 code16/second.py > data16/second.log 2>&1
echo done > data16/chain.done
