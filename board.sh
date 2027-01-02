#!/bin/bash
# board.sh KIND PART: KIND v256 or scalar. Results go to out/.
set -uo pipefail
k=$1; part=$2; mkdir -p out; chmod +x bin/bench-*; lscpu > out/system.txt; rc=0
cpu() {  # the CPU that worked least in 3 seconds, of those that this job may use
  local a b ok; busy() { awk '/^cpu[0-9]/ { print substr($1, 4), $2 + $3 + $4 + $7 + $8 + $9 }' /proc/stat; }
  a=$(busy); sleep 3; b=$(busy); ok=$(taskset -pc $$ | sed 's/.*: //')
  paste <(echo "$a") <(echo "$b") | awk -v ok="$ok" 'BEGIN { m = split(ok, p, ","); for (i = 1; i <= m; i++) { c = split(p[i], q, "-"); for (j = q[1]; j <= (c > 1 ? q[2] : q[1]); j++) may[j] = 1 } } ($1 in may) { print $4 - $2, $1 }' | sort -n | head -1 | cut -d' ' -f2
}
run() {  # run NAME PROGRAM OPTIONS...
  local n=$1 b=$2 c t=$SECONDS; shift 2; c=$(cpu)
  bin/$b "$@" --cpu "$c" --quiet --csv out/$n.csv > out/$n.txt 2>&1 || { rc=1; echo "FAILED"; tail -3 out/$n.txt; }
  echo "$n: CPU $c, $((SECONDS - t)) s, $(uptime)"
}
if [ $part = try ]; then
  run try bench-$k --sizes 64,96,1024 --trials 1 --rounds 10; run try-novec bench-$k-novec --sizes 64,96,1024 --trials 1 --rounds 10 --engines pffft,pocketfft
  run try-v110 bench-lib --lib A=bin/old.so --lib B=bin/$k-new.so --sizes 64,1024 --trials 1 --rounds 10; grep -h "^# cpu\|^# counter\|^# pffft_simd" out/*.csv; head -60 out/try.txt; exit $rc
fi
# PocketFFT: on the boards with vectors without GCC's automatic vector code, which is slower and stops with a bus error on the X60
E=pffft,fftpack,fftw-est,kissfft,green,ooura; [ $k = scalar ] && E=$E,pocketfft
case $part in
sweep) for p in f32 f64; do for x in real cplx; do
    e=$E,fftw-meas; [ $p = f64 ] && e=${e/kissfft,green,/}  # these two have no double precision
    run $p-$x bench-$k --prec $p --xform $x --trials 3 --engines $e
    [ $k = v256 ] && run $p-$x-pocketfft bench-$k-novec --prec $p --xform $x --trials 3 --engines pffft,pocketfft; done; done
  for i in 2 3; do  # the long lengths vary more
    run long$i bench-$k --prec f32,f64 --xform real,cplx --trials 3 --min 16385 --engines $E
    [ $k = v256 ] && run long-pocketfft$i bench-$k-novec --prec f32,f64 --xform real,cplx --trials 3 --min 16385 --engines pffft,pocketfft; done;;
split) o=(); d=$(mktemp -d)  # the same library with other limits for the split; D2 is a second copy of the default
  for l in D D2 s256k s512k s1m s2m s4m; do cp bin/$k-new.so $d/$l.so; o+=(--lib $l=$d/$l.so); [ $l = D ] || [ $l = D2 ] || o+=(--tune $l=split=${l#s}); done
  for p in f32 f64; do for x in real cplx; do run split-$p-$x bench-lib "${o[@]}" --prec $p --xform $x --trials 3 --case-seconds 0.6 --sizes 32768,49152,65536,98304,131072,196608,262144,393216,524288,1048576; done; done;;
v110) for i in 1 2 3; do d=$(mktemp -d); cp bin/old.so $d/a$i.so; cp bin/$k-new.so $d/b$i.so
    run v110-$i bench-lib --lib A=$d/a$i.so --lib B=$d/b$i.so --trials 2 --sizes pow2,96,160,480,1152,1440,2400,4000,15360,48000,100000; done;;
esac
exit $rc
