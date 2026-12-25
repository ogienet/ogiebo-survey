#!/bin/bash
# east: wait for any new .done file (max N s), recording how many bytes each archive download in this folder has streamed (completeness check)
# usage: waitf.sh "field [field ...]" N   -> returns as soon as one of the named fields has a .done file
cd /home/claude/east; n=$(( ${2:-560}/5 ))
for i in $(seq 1 $n); do
  for p in $(pgrep -f "pget.py mast/hlsp/tglc"); do
    [ "$(readlink /proc/$p/cwd 2>/dev/null)" = /home/claude/east ] || continue
    k=$(tr '\0' ' ' < /proc/$p/cmdline 2>/dev/null | grep -o 's00[0-9]*-cam[0-9]' | head -1); b=$(awk '/wchar/{print $2}' /proc/$p/io 2>/dev/null)
    [ -n "$k" ] && [ -n "$b" ] && echo "$k $b $(date +%T)" > work/stream_$k.txt
  done
  for f in $1; do [ -f work/$f.done ] && break 2; done
  sleep 5
done
./status.sh
