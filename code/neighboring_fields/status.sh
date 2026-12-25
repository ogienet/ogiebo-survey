#!/bin/bash
# east: progress, completeness and disk check (read-only except for its own printout)
cd /home/claude/east
echo "$(date +%T) load $(cut -d' ' -f1-3 /proc/loadavg) free $(df -BG --output=avail /home/claude | tail -1 | tr -d ' ') mem_avail $(free -m | awk '/Mem/{print $7}')M tpfb $(du -sh tpfb | cut -f1) ($(ls tpfb | wc -l) files)"
for s in $(pgrep -f "^/bin/bash .*run_east(_b)?.sh s00"); do echo "script $s: $(tr '\0' ' ' < /proc/$s/cmdline | cut -c1-160)"; done
for p in $(pgrep -f "pget.py mast/hlsp/tglc"); do [ "$(readlink /proc/$p/cwd)" = /home/claude/east ] || continue; k=$(tr '\0' ' ' < /proc/$p/cmdline | grep -o 's00[0-9]*-cam[0-9]' | head -1); b=$(awk '/wchar/{print $2}' /proc/$p/io); T=$(awk -v k=$k '$1==k{print $2}' work/archive_sizes.txt); e=$(ps -o etimes= -p $p | tr -d ' '); awk -v k=$k -v b=$b -v T=$T -v e=$e -v q=$(ps -o ppid= -p $p | tr -d ' ') 'BEGIN{r=b/e; printf "  streaming %s (script %s) %.2f of %.2f GB = %.0f%%, %.1f MB/s, about %.0f min left\n",k,q,b/1e9,T/1e9,100*b/T,r/1e6,(T-b)/r/60}'; done
echo "done: $(ls work/*.done 2>/dev/null | xargs -n1 basename 2>/dev/null | tr '\n' ' ')"
echo "-- log.txt"; cat work/log.txt; echo "-- log_b.txt"; cat work/log_b.txt 2>/dev/null
[ -s work/err.log ] && { echo "!! err.log:"; tail -20 work/err.log; } || echo "err.log empty"
[ "$1" = full ] || exit 0   # the per-field file check reads every csv, so only on request
for f in work/s00*-cam*.done; do [ -f "$f" ] || continue; k=$(basename ${f%.done}); c=work/$k.csv; t=""; [ -f work/stream_$k.txt ] && t=$(awk -v T=$(awk -v k=$k '$1==k{print $2}' work/archive_sizes.txt) '{printf "last seen streamed %.1f%%",100*$2/T}' work/stream_$k.txt); echo "$k rows $(($(wc -l < $c)-1)) by ccd: $(tail -n +2 $c | cut -d, -f10 | sort | uniq -c | awk '{printf "%s:%s ",$2,$1}') badcols $(awk -F, 'NF!=38' $c | wc -l) $t"; done
