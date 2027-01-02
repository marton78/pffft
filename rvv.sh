#!/bin/bash
# rvv.sh PART gcc14|clang19   One part of the measurements on a RISC-V board. Results go to out/.
set -uo pipefail
part=$1; cc=$2; mkdir -p out; out=$PWD/out; top=$PWD
case $cc in gcc14) export CC=gcc-14 CXX=g++-14;; clang19) export CC=clang-19 CXX=clang++-19;; esac
M=c136dfb36314058c8e2fcbca5cd5a113b083ea26; N=fcaa9051b7d597d0544d85b6ea05d4ef0831fb79
Z="-DTARGET_C_ARCH=rv64gcv_zvl256b -DTARGET_CXX_ARCH=rv64gcv_zvl256b"
{ uname -a; lscpu; sed -n 1,20p /proc/cpuinfo; $CC --version; uptime
  for c in /sys/devices/system/cpu/cpu[0-9]*/cache/index2; do echo "$c $(cat $c/size $c/shared_cpu_list | tr '\n' ' ')"; done; } > $out/system.txt 2>&1
grep index2 $out/system.txt
idle() {  # the CPU that worked least in the last 3 seconds
  python3 - <<'P'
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
}
fail=0
run() {  # run NAME COMMAND...: on an idle CPU, with the output and the time in the log
  local n=$1 cpu; shift; cpu=$(idle); echo "::group::$n"; echo "CPU $cpu, $(uptime)"; local t=$SECONDS
  taskset -c "$cpu" "$@" 2>&1 | grep -v "^f[36][24] .* n=[0-9]*$" | tee $out/$n.txt; local rc=${PIPESTATUS[0]}
  echo "$n: rc $rc, $((SECONDS - t)) s, $(uptime)" | tee -a $out/times.txt; echo "::endgroup::"; [ $rc = 0 ] || fail=1
}
campaign() {  # campaign NAME LENGTHS KINDS LAUNCHES ORDERS OPTIONS...
  local n=$1 s=$2 k=$3 l=$4 o=$5; shift 5
  (cd $top/../tools && run $n python3 benchmarks/compare_many.py A=$M A2=$M B=$N --orders $o --order-offset A2=100 \
    --cmake "*=-DTARGET_C_ARCH=none -DTARGET_CXX_ARCH=none" --sizes $s --xform real,cplx --kinds $k --directions forward,backward \
    --launches $l --trials 1 --batch-us 200 --no-save-libs "$@" -o $out/$n.csv; exit $fail) || fail=1
}
O3=plain,seed:1,seed:2
case $part in
1a) git worktree add -q ../tools origin/scratch/riscv-boards-tools || exit 1
    campaign short 16,32,48,64,80,96,128,144,160,192,240,256,288,320,384,400,432,480,512,576,640,720,768,800,864,960,1024 ordered,unordered,in-place 2 $O3 --rounds 40
    campaign medium 1152,1280,1536,1920,2048,2304,2560,3072,3840,4096,4608,5120,6144,7680,8192,9216,10240,12288,15360,16384 ordered,unordered,in-place 2 $O3 --rounds 30 --case-seconds 0.4;;
1b) git worktree add -q ../tools origin/scratch/riscv-boards-tools || exit 1
    campaign large 20480,32768,36864,49152,65536 ordered,unordered,in-place 2 $O3 --rounds 20 --case-seconds 0.5
    campaign functions 32,48,64,96,128,160,240,256,480,512,1024,1920,4096,8192,16384 zreorder,zconvolve,zconvolve-accumulate,convolve,setup 2 $O3 --rounds 30 --case-seconds 0.4
    campaign long 131072,196608,262144,327680,524288,786432,1048576 ordered,unordered,in-place 2 plain,seed:1 --rounds 16 --case-seconds 0.5;;
2-f32|2-f64) run tune-${part#2-} python3 benchmarks/tune.py --prec ${part#2-} --cmake="$Z" -o $out/tune-${part#2-};;
37) L=128,256,512,1024,2048,4096,8192,16384,32768,49152
    run point3 python3 benchmarks/compare.py . . --prec f32 --tune A=eight=0 --cmake "*=$Z" --sizes $L -o $out/point3.csv
    run point7 python3 benchmarks/compare.py ee1757b2 . --prec f32 --xform real --cmake "*=$Z" --sizes $L -o $out/point7.csv
    run point7-again python3 benchmarks/compare.py ee1757b2 . --prec f32 --xform real --cmake "*=$Z" --sizes $L -o $out/point7-again.csv;;
5)  git worktree add -q ../early origin/scratch/early-work-read || exit 1; cd ../early
    run point5 python3 benchmarks/compare_many.py base=HEAD read=HEAD --in-place --prec f64 --xform cplx --cmake "*=$Z" \
        --tune base=split=never --tune read=split=never,early_min=176k,early_max=320k --sizes 10240,11520,12288,15360,16384,20480,24576 -o $out/point5.csv
    run point5-l2 python3 benchmarks/compare_many.py base=HEAD read=HEAD --in-place --prec f64 --xform cplx --cmake "*=$Z" \
        --tune base=split=never --tune read=split=never,early_min=1408k,early_max=2560k --sizes 81920,92160,98304,122880,131072,163840,196608 -o $out/point5-l2.csv;;
row) W=whole_lines_real=32k,eight=1024m
    run row python3 benchmarks/compare_many.py old=HEAD old2=HEAD a=HEAD b=HEAD c=HEAD --prec f32,f64 --xform real,cplx --cmake "*=$Z" \
        --tune a=split_real=1536k,split_complex=2m,level_sweeps_complex=8,$W --tune b=split_real=1m,split_complex=1536k,level_sweeps_complex=8,$W \
        --tune c=split_real=2m,split_complex=2m,level_sweeps_complex=0,$W --launches 3 --trials 1 \
        --sizes 4096,8192,16384,32768,65536,73728,98304,122880,131072,147456,163840,196608,245760,262144,294912,327680,393216,491520,524288,589824,655360,786432,983040,1048576,1179648,1310720,1572864,1966080,2097152,2359296,2621440,3145728,3932160,4194304 \
        -o $out/row.csv;;
real) run real python3 benchmarks/compare_many.py old=HEAD old2=HEAD m1=HEAD m15=HEAD m2=HEAD m4=HEAD --prec f32,f64 --xform real --cmake "*=$Z" \
        --tune m1=split_real=1m --tune m15=split_real=1536k --tune m2=split_real=2m --tune m4=split_real=4m --launches 3 --trials 1 \
        --sizes 131072,147456,163840,196608,245760,262144,294912,327680,393216,491520,524288,589824,655360,786432,983040,1048576,1310720,1572864,2097152,2621440,3145728,4194304 \
        -o $out/real.csv;;
real2) W=whole_lines_real=32k
    (while :; do echo "$(date +%T) $(cat /proc/loadavg)"; sleep 15; done) > $out/load.txt & L=$!
    run real2 python3 benchmarks/compare_many.py old=HEAD old2=HEAD m1=HEAD m15=HEAD m2=HEAD m2n=HEAD m4=HEAD --prec f32,f64 --xform real --cmake "*=$Z" \
        --tune m1=split_real=1m,$W --tune m15=split_real=1536k,$W --tune m2=split_real=2m,$W --tune m2n=split_real=2m --tune m4=split_real=4m,$W --launches 3 --trials 1 \
        --sizes 131072,147456,163840,196608,245760,262144,294912,327680,393216,491520,524288,589824,655360,786432,983040,1048576,1310720,1572864,2097152,2621440,3145728,4194304 \
        -o $out/real2.csv; kill $L;;
final2) O=951e4c3e33479063d3cc41bc3b6bff8374ccd42a~1
    cmake -S . -B ../t -G Ninja -DCMAKE_BUILD_TYPE=Release $Z > $out/cmake.txt 2>&1 && ninja -C ../t -j4 > $out/ninja.txt 2>&1 || fail=1
    ctest --test-dir ../t -j4 > $out/ctest.txt 2>&1 || fail=1; tail -5 $out/ctest.txt
    [ $cc = clang19 ] || { (while :; do echo "$(date +%T) $(cat /proc/loadavg)"; sleep 15; done) > $out/load.txt & L=$!
    run final python3 benchmarks/compare_many.py old=$O old2=$O new=951e4c3e33479063d3cc41bc3b6bff8374ccd42a --prec f32,f64 --xform real --cmake "*=$Z" --launches 3 --trials 1 \
        --sizes 4096,6144,8192,12288,16384,24576,32768,49152,65536,73728,98304,122880,131072,147456,163840,196608,245760,262144,294912,327680,393216,491520,524288,589824,655360,786432,983040,1048576,1179648,1310720,1572864,1966080,2097152,2359296,2621440,3145728,3932160,4194304 \
        -o $out/final.csv; kill $L; };;
final) O=$(git rev-parse bc6f7bad707bfd74fb96114ef2377d587622559b~1)
    cmake -S . -B ../t -G Ninja -DCMAKE_BUILD_TYPE=Release $Z > $out/cmake.txt 2>&1 && ninja -C ../t -j4 > $out/ninja.txt 2>&1 || fail=1
    ctest --test-dir ../t -j4 > $out/ctest.txt 2>&1 || fail=1; tail -5 $out/ctest.txt
    run final python3 benchmarks/compare_many.py old=$O old2=$O new=bc6f7bad707bfd74fb96114ef2377d587622559b --prec f32,f64 --xform real,cplx --cmake "*=$Z" --launches 3 --trials 1 \
        --sizes 4096,8192,16384,32768,65536,73728,98304,122880,131072,147456,163840,196608,245760,262144,294912,327680,393216,491520,524288,589824,655360,786432,983040,1048576,1179648,1310720,1572864,1966080,2097152,2359296,2621440,3145728,3932160,4194304 \
        -o $out/final.csv;;
esac
cat $out/times.txt; exit $fail
