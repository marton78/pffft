#!/bin/bash
# board.sh KIND PART: KIND gcc or clang. Results go to out/.
set -uo pipefail
k=$1; part=$2; mkdir -p out; chmod +x bin/bench-*; lscpu > out/system.txt; rc=0
cpu() {  # the CPU that worked least in 3 seconds, of those that this job may use
  local a b ok; busy() { awk '/^cpu[0-9]/ { print substr($1, 4), $2 + $3 + $4 + $7 + $8 + $9 }' /proc/stat; }
  a=$(busy); sleep 3; b=$(busy); ok=$(taskset -pc $$ | sed 's/.*: //')
  paste <(echo "$a") <(echo "$b") | awk -v ok="$ok" 'BEGIN { m = split(ok, p, ","); for (i = 1; i <= m; i++) { c = split(p[i], q, "-"); for (j = q[1]; j <= (c > 1 ? q[2] : q[1]); j++) may[j] = 1 } } ($1 in may) { print $4 - $2, $1 }' | sort -n | head -1 | cut -d' ' -f2
}
run() {  # run NAME PROGRAM OPTIONS...
  local n=$1 b=$2 c t=$SECONDS; shift 2; c=$(cpu)
  bin/$b "$@" --cpu "$c" --quiet --csv out/$k-$n.csv > out/$k-$n.txt 2>&1 || { rc=1; echo "FAILED"; tail -3 out/$k-$n.txt; }
  echo "$n: CPU $c, $((SECONDS - t)) s, $(uptime)"
}
libs() {  # libs LABEL[=TUNING]...: options for copies of the library, each with its tuning; the first is the reference
  o=(); for a in "$@"; do l=${a%%=*}; cp bin/$k.so $d/$l.so; o+=(--lib $l=$d/$l.so); [ $a = $l ] || o+=(--tune "$l=${a#*=}"); done
}
d=$(mktemp -d)
for p in f32 f64; do for x in real cplx; do
  libs D D2 s128k=split=128k s192k=split=192k s256k=split=256k s384k=split=384k s512k=split=512k
  run limit-$p-$x bench-lib "${o[@]}" --prec $p --xform $x --trials 3 --case-seconds 0.5 --sizes 20480,32768,40960,49152,57600,65536,81920,98304,131072,163840,262144
  libs D=split=256k D2=split=256k ls0=split=256k,level_sweeps=0 ls8=split=256k,level_sweeps=8 w16k=split=256k,whole_lines=16k w64k=split=256k,whole_lines=64k w256k=split=256k,whole_lines=256k
  run rest-$p-$x bench-lib "${o[@]}" --prec $p --xform $x --trials 3 --case-seconds 0.5 --sizes 4096,8192,16384,24576,32768,65536,98304,262144,524288,1048576
done; done; exit $rc
