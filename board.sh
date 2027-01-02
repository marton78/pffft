#!/bin/bash
# board.sh s|v PREC...: times the libraries bin/s-* or bin/v-*, three launches with the libraries in another order
set -uo pipefail
k=$1; shift; mkdir -p out; chmod +x bin/bench_fft; lscpu > out/system.txt
busy() { awk '/^cpu[0-9]/ { print substr($1, 4), $2 + $3 + $4 + $7 + $8 + $9 }' /proc/stat; }
a=$(busy); sleep 3; b=$(busy)  # the CPU that worked least in these 3 seconds, of those that this job may use
ok=$(taskset -pc $$ | sed 's/.*: //')
cpu=$(paste <(echo "$a") <(echo "$b") | awk -v ok="$ok" 'BEGIN { m = split(ok, p, ","); for (i = 1; i <= m; i++) { k = split(p[i], q, "-"); for (j = q[1]; j <= (k > 1 ? q[2] : q[1]); j++) may[j] = 1 } } ($1 in may) { print $4 - $2, $1 }' | sort -n | head -1 | cut -d' ' -f2)
echo "CPU $cpu of $ok"; [ -n "$cpu" ] || exit 1
rc=0
for t in 1 2 3; do for v in 19 21 23; do
  L=(A B C D); libs=(); d=$(mktemp -d); for i in 0 1 2 3; do l=${L[(i * (t % 2 ? 1 : 3) + t) % 4]}$v; cp bin/$k-$l.so $d/$i.so; libs+=(--lib "$l=$d/$i.so"); done
  for dir in forward backward; do
    bin/bench_fft "${libs[@]}" --direction $dir --prec "$1" --xform real,cplx --sizes 32,64,96,128,160,256,288,480,512,1024,1920,2048,4096,8192,16384 \
      --rounds 20 --batch-us 200 --case-seconds 0.3 --cpu "$cpu" --quiet --csv out/$k-$v-$dir-$t.csv > out/$k-$v-$dir-$t.txt 2>&1 || { rc=1; tail -5 out/$k-$v-$dir-$t.txt; }
  done; uptime
done; done; exit $rc
