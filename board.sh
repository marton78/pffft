#!/bin/bash
# board.sh s|v PREC...: times the libraries bin/s-* or bin/v-*, three launches with the libraries in another order
set -uo pipefail
k=$1; shift; mkdir -p out; chmod +x bin/bench_fft; lscpu > out/system.txt
cpu=$(python3 - <<'P'
import os, time
def busy():
    d = {}
    for l in open("/proc/stat"):
        f = l.split()
        if f[0].startswith("cpu") and f[0] != "cpu": v = list(map(int, f[1:])); d[int(f[0][3:])] = sum(v[:3]) + sum(v[5:8])
    return d
a = busy(); time.sleep(3); b = busy(); ok = os.sched_getaffinity(0)
print(min((b[c] - a[c], c) for c in b if c in ok)[1])
P
)
L=(A19 B19 C19 A23 B23 C23); rc=0
for t in 1 2 3; do
  libs=(); d=$(mktemp -d); for i in 0 1 2 3 4 5; do l=${L[(i * (t % 2 ? 1 : 5) + t * 2) % 6]}; cp bin/$k-$l.so $d/$i.so; libs+=(--lib "$l=$d/$i.so"); done
  for dir in forward backward; do
    bin/bench_fft "${libs[@]}" --direction $dir --prec "$1" --xform real,cplx --sizes 32,64,96,128,160,256,288,480,512,1024,1920,2048,4096,8192,16384 \
      --rounds 20 --batch-us 200 --case-seconds 0.3 --cpu "$cpu" --quiet --csv out/$k-$dir-$t.csv > out/$k-$dir-$t.txt 2>&1 || { rc=1; tail -5 out/$k-$dir-$t.txt; }
  done; uptime
done; exit $rc
