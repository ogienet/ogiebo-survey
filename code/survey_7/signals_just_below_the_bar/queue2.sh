#!/bin/bash
# the other batches of the full tests, two at a time
cd /home/claude
one(){ n=$1; a=$2; b=$3; shift 3; [ -e np$n ] || bash mkbatch.sh np$n skeptic$a skeptic$b > nb/mk$n.out 2>&1; for d in np20 np21 np22 np23 np24 np25 np5 np6 np7 np8 np9 np10 np11 np12 np13 np14 np15 np16 np17 np18 np19; do cp -n $d/work/tmpl_*.npz $d/work/tmplset_*.txt np$n/work/ 2>/dev/null; done; bash batch6.sh np$n skeptic$a skeptic$b $* > nb/b$n.out 2>&1; }
export -f one
printf '%s\n' "28 58 59 302900620 287136922 174907549 741741627 66272083 1001109907 419918539 87304702" "29 60 61 69255815 247049258 12800673 230027651 47877541 372394079 445073245 460002537" "30 62 63 318944754 445402672 374306777 373878027 251412134 408726999 193867112 8497491" "31 64 65 55123988 321897972 117097797 233507158 374270928 396339342 446171342" "32 66 67 346304854 469460976 1400897859 20431105 190377122 229615280 332368326" | xargs -P 2 -I{} bash -c 'one {}'
echo "queue2 done $(date +%T)" >> nb/queue.log
