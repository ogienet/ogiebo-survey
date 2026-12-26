#!/bin/bash
# every table and number of paper V from the result files, then the text
cd /home/claude/v5; export PYTHONWARNINGS=ignore
python3 build5.py /home/claude/v5/table.csv $(cat cands.txt) > build5.out 2>&1 || { tail -5 build5.out; exit 1; }
python3 second5.py > second5.out 2>&1 || { tail -5 second5.out; exit 1; }
python3 tests5.py > tests5.out 2>&1 || { tail -5 tests5.out; exit 1; }
python3 mkodds.py
python3 nb5.py > nb5.out 2>&1 || tail -3 nb5.out
python3 facts5.py > facts5.out 2>&1 || { tail -5 facts5.out; exit 1; }
python3 counts5.py > counts5.out 2>&1 || { tail -5 counts5.out; exit 1; }
python3 edit5.py > edit5.out 2>&1 || { tail -5 edit5.out; exit 1; }
python3 hand5.py > hand5.out 2>&1 || { tail -5 hand5.out; exit 1; }
python3 paper5.py || exit 1
echo "all built $(date +%T)"
