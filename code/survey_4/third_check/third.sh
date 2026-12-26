#!/bin/bash
cd /home/claude/skeptic7; export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/home/claude/skeptic7/code SKSET=n DUST=min OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 code/extract.py > data/extract.log 2>&1; python3 code/secqa.py > data/secqa.out 2>&1; echo READY >> data/secqa.out
