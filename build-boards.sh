#!/bin/bash
# build-boards.sh: bench_fft with all libraries, static, for both kinds of boards, and pffft 1.1.0 and this version as shared libraries. To bin/.
set -euo pipefail
OLD=c14802c; top=$PWD; mkdir -p bin b src; git archive $OLD | tar -x -C src
X="-G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_SYSTEM_NAME=Linux -DCMAKE_SYSTEM_PROCESSOR=riscv64 -DCMAKE_C_COMPILER=riscv64-linux-gnu-gcc-14 -DCMAKE_CXX_COMPILER=riscv64-linux-gnu-g++-14 -DPFFFT_BUILD_TESTS=OFF -DPFFFT_BUILD_EXAMPLES=OFF"
one() {  # one KIND MARCH FFTW_ARGS
  local k=$1 m=$2 f=$3 c=
  python3 - "$k" "$m" "$f" <<'Y' > b/$k-fftw.log 2>&1
import sys; sys.path.insert(0, "benchmarks"); import build_fftw
k, m, f = sys.argv[1:]
build_fftw.build("b/fftw-" + k, cc="riscv64-linux-gnu-gcc-14", cflags="-O3 -march=" + m, host="riscv64-linux-gnu", configure_args=f.split())
Y
  for v in "" -novec; do  # PocketFFT: GCC's automatic vector code stops with a bus error on some CPUs
    [ -z $v ] || c="-DCMAKE_C_FLAGS=-fno-tree-vectorize"
    cmake -S . -B b/$k$v $X -DTARGET_C_ARCH=$m -DTARGET_CXX_ARCH=$m -DPFFFT_BUILD_BENCHMARKS=ON -DPFFFT_USE_BENCH_FFTW=ON -DFFTW3_ROOT=$top/b/fftw-$k -DCMAKE_EXE_LINKER_FLAGS=-static $c > b/$k$v.log 2>&1
    cmake --build b/$k$v --target bench_fft >> b/$k$v.log 2>&1 || { tail -40 b/$k$v.log; return 1; }
    cp $(find b/$k$v -name bench_fft -type f) bin/bench-$k$v
  done
  cmake -S . -B b/$k-so $X -DTARGET_C_ARCH=$m -DTARGET_CXX_ARCH=$m -DBUILD_SHARED_LIBS=ON -DPFFFT_BUILD_BENCHMARKS=OFF > b/$k-so.log 2>&1
  cmake --build b/$k-so --target PFFFT >> b/$k-so.log 2>&1; cp -L $(find b/$k-so -name libpffft.so | head -1) bin/$k-new.so
}
old() {  # 1.1.0: without vectors, which it has no code for; and a bench_fft that can load libraries
  cmake -S src -B b/old $X -DTARGET_C_ARCH=rv64gc -DTARGET_CXX_ARCH=rv64gc -DBUILD_SHARED_LIBS=ON -DPFFFT_BUILD_BENCHMARKS=OFF > b/old.log 2>&1
  cmake --build b/old --target PFFFT >> b/old.log 2>&1 || { tail -40 b/old.log; return 1; }; cp -L $(find b/old -name libpffft.so | head -1) bin/old.so
  cmake -S . -B b/h $X -DTARGET_C_ARCH=none -DTARGET_CXX_ARCH=none -DPFFFT_BUILD_BENCHMARKS=ON -DPFFFT_USE_BENCH_FFTW=OFF > b/h.log 2>&1
  cmake --build b/h --target bench_fft >> b/h.log 2>&1 || { tail -40 b/h.log; return 1; }; cp $(find b/h -name bench_fft -type f) bin/bench-lib
}
python3 -c 'import sys; sys.path.insert(0, "benchmarks"); import build_fftw; build_fftw.fetch()'
p=(); one v256 rv64gcv_zvl256b "--enable-generic-simd128 --enable-generic-simd256" & p+=($!); one scalar rv64gc "" & p+=($!); old & p+=($!)
for j in "${p[@]}"; do wait $j || { tail -30 b/*-fftw.log; exit 1; }; done
ls -l bin
