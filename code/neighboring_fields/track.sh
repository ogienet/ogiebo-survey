#!/bin/bash
# east: every 3 s, note how many bytes each archive download run from this folder has streamed. A field whose last note is well below 100% was cut short.
cd /home/claude/east; end=$(( $(date +%s) + ${1:-7000} ))
while [ $(date +%s) -lt $end ]; do
  for p in $(pgrep -f "^python3 ../pget.py mast/hlsp/tglc"); do
    [ "$(readlink /proc/$p/cwd 2>/dev/null)" = /home/claude/east ] || continue
    k=$(tr '\0' ' ' < /proc/$p/cmdline 2>/dev/null | grep -o 's00[0-9]*-cam[0-9]' | head -1); b=$(awk '/wchar/{print $2}' /proc/$p/io 2>/dev/null)
    [ -n "$k" ] && [ -n "$b" ] && [ "$b" -gt 0 ] && echo "$k $b $(date +%T) pid $p" > work/stream_$k.txt
  done
  sleep 3
done
