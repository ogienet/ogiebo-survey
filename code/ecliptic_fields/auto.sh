#!/bin/bash
# Gaia check -> star properties -> ground photometry -> full battery -> fixed rules
cd /home/claude/belt; python3 flagA2.py | sed -n 1p
timeout 400 python3 stageB.py 2.3 0 200 > work/stageB_log.txt 2>&1; tail -1 work/stageB_log.txt | cut -c1-120
python3 sel.py > work/sel.txt; cat work/sel.txt | wc -w
timeout 200 python3 addfin.py $(cat work/sel.txt) > /dev/null 2>&1
timeout 400 python3 stageC2.py $(cat work/sel.txt) > work/ztf_log.txt 2>&1
timeout 500 python3 gauntlet.py $(cat work/sel.txt) 2>&1 | cut -c1-60 | tail -1
python3 judgeB.py
