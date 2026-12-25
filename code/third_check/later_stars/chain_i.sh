#!/bin/bash
cd /home/claude/skeptic3; export PYTHONDONTWRITEBYTECODE=1
SKSET=7 nice -n 5 python3 code16/fine.py > data7/fine.out 2>&1; unset SKSET; nice -n 5 python3 code16/fine.py > data16/fine.out 2>&1; echo done > data_e/chain_i.log
