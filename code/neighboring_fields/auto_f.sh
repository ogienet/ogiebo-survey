#!/bin/bash
# second half for newly confirmed dips: Gaia check -> cheap rules -> ground photometry -> battery -> fixed rules
cd /home/claude/east
timeout 600 python3 stageB.py 2.3 0 300 > work/stageB_log.txt 2>&1; tail -1 work/stageB_log.txt | cut -c1-120
python3 sel.py > work/sel.txt; wc -w < work/sel.txt
timeout 250 python3 addfin.py $(cat work/sel.txt) > work/addfin.txt 2>&1
python3 pre.py > work/pre.txt; tail -1 work/pre.txt
timeout 2400 nice -n 3 python3 stageC2.py $(cat work/sel2.txt) > work/ztf_log2.txt 2>&1; echo "ztf done"
timeout 3000 nice -n 3 python3 gauntlet.py $(cat work/sel2.txt) 2>&1 | cut -c1-60 | tail -1
python3 judgeB.py
