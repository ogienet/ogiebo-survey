#!/bin/bash
# hidden moving star in the Gaia spectra, for the three undecided stars (share of light and swing from joint.csv / second_hidden.csv)
cd /home/claude/skeptic3; export SKSET=e PYTHONDONTWRITEBYTECODE=1
nice -n 5 python3 code16/twolines6.py 274928255 0.29 26 5240 4776 8
nice -n 5 python3 code16/twolines6.py 274928255 0.42 22 5240 4776 8
nice -n 5 python3 code16/twolines6.py 116246863 0.35 27 5240 4776 8
nice -n 5 python3 code16/twolines6.py 157365014 0.28 24 4776 4261 8
echo done
