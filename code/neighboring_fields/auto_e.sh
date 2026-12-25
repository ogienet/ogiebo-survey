#!/bin/bash
# ground photometry -> battery -> fixed rules, for the stars in work/sel2.txt
cd /home/claude/east
timeout 2400 nice -n 3 python3 stageC2.py $(cat work/sel2.txt) > work/ztf_log2.txt 2>&1; echo "ztf done"
timeout 2400 nice -n 3 python3 gauntlet.py $(cat work/sel2.txt) 2>&1 | cut -c1-60 | tail -1
python3 judgeB.py
