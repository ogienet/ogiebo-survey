#!/bin/bash
# sectors, neighbours, stellar parameters (bulk files), Gaia brightness histories (ESA data server) and ZTF
cd /home/claude/skeptic8; export PYTHONPATH=/home/claude/skeptic8/code; IDS=$(python3 -c "import pandas as pd;print(*pd.read_csv('targets_all.csv').tic)")
python3 code/sectors.py | cut -c1-200
python3 code/prep_bulk.py
python3 code/gaia_ep.py EPOCH_PHOTOMETRY | cut -c1-90 &
python3 code/ztf_get.py $IDS | cut -c1-120 & wait
echo STEP1_DONE
