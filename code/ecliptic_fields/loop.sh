#!/bin/bash
cd /home/claude/belt; python3 vet1.py 1 | grep -E "rows|sin" ; python3 stageA.py | tail -1; python3 showA.py; timeout ${1:-540} python3 stageA2.py | cut -c1-200; python3 flagA2.py | sed -n 1p
