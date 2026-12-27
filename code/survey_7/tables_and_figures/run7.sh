#!/bin/bash
# rebuild every table of paper VII for the stars at the bar: run7.sh tic:npNN ...
cd /home/claude/p7; export OMP_NUM_THREADS=1
python3 build5.py /home/claude/p7/table.csv "$@" > build5.out 2>&1 || { tail -3 build5.out; exit 1; }
python3 - <<'P'
import pandas as pd
T=pd.read_csv('/home/claude/p7/table.csv'); o=pd.read_csv('/home/claude/p7/odds_all.csv').set_index('tic'); o.loc[T.tic].reset_index().to_csv('/home/claude/p7/odds_final.csv',index=False); print(len(T),'stars'); print(o.loc[T.tic].round(3).T.to_string())
P
python3 tests5.py > tests5.out 2>&1 || tail -3 tests5.out; python3 second5.py > second5.out 2>&1 || tail -3 second5.out
python3 facts5.py > facts5.out 2>&1 || tail -5 facts5.out; python3 star5.py > star5.out 2>&1 || tail -5 star5.out
