#!/bin/bash
# usage: dropfit.sh base tic drop tag   (runs the published size fit again, once as published and once without a TESS sector; the published files are put back)
cd /home/claude/$1; export PYTHONPATH=/home/claude/$1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MYEPH=1
mkdir -p /home/claude/v5/drop; cp -p work/final3_$2.pkl /home/claude/v5/drop/keep_$2.pkl
rm -f /home/claude/v5/drop/$2_$4.csv
FIN=/home/claude/v5/drop/$2_$4.csv DROP=$3 python3 final_fit3n.py n17 $2 > /home/claude/v5/drop/$2_$4.txt 2>&1
mv work/final3_$2.pkl /home/claude/v5/drop/$2_$4.pkl; cp -p /home/claude/v5/drop/keep_$2.pkl work/final3_$2.pkl
