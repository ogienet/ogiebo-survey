#!/bin/bash
# a fresh set of folders for the next batch of full checks, copied from np6/skeptic14/skeptic15 without their data: mkbatch.sh np7 skeptic16 skeptic17
cd /home/claude; F=$1; A=$2; B=$3; [ -e $F ] && { echo "$F exists"; exit 1; }
mkdir -p $F/work/ztf $F/tpfb $F/cache $A/out $A/gaia $A/ztf $A/cut $B/data
ln -sfn tpfb $F/tpf; cp np6/*.py np6/*.sh $F/; touch $F/laptop_gaia.txt; cp -r skeptic14/code $A/code; cp skeptic14/*.py skeptic14/*.sh $A/; cp -r skeptic15/code $B/code; cp skeptic15/chain_n.sh $B/; rm -rf $F/__pycache__ $A/code/__pycache__ $B/code/__pycache__
cp -L skeptic14/gaia/ctl_ms.csv skeptic14/gaia/ctl_rverr.csv $A/gaia/; cp -L skeptic14/ztf/partition_info.csv $A/ztf/
for x in $(ls -d skeptic14/*/ | xargs -n1 basename); do case $x in out|gaia|ztf|cut|code) ;; *) echo "extra folder in skeptic14: $x"; [ -L skeptic14/$x ] && cp -P skeptic14/$x $A/ ;; esac; done
grep -rlE "np6|skeptic14|skeptic15" $F $A $B --include=*.py --include=*.sh | xargs sed -i -E "s/\bnp6\b/$F/g; s/skeptic14/$A/g; s/skeptic15/$B/g"
grep -rnE "np6|skeptic14|skeptic15" $F $A $B --include=*.py --include=*.sh | wc -l
