#!/bin/bash
# cross.sh: bench_fft and the libraries of both trials, with Clang 19 and 23, for riscv64. Results go to bin/.
set -euo pipefail
B=405571399c5588d69911b2ddf9f316c70f71e625; S=4fa0a01da373874de27220abdf4308bff02bc701; T=6959c4a8cf4993f091c32f9cfb2c179d9d0712cc
X="-G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_SYSTEM_NAME=Linux -DCMAKE_SYSTEM_PROCESSOR=riscv64 -DCMAKE_C_COMPILER_TARGET=riscv64-linux-gnu -DCMAKE_CXX_COMPILER_TARGET=riscv64-linux-gnu -DCMAKE_FIND_ROOT_PATH=/usr/riscv64-linux-gnu -DPFFFT_BUILD_TESTS=OFF -DPFFFT_BUILD_EXAMPLES=OFF"
mkdir -p bin b src
for r in $B $S $T; do mkdir -p src/$r; git archive $r | tar -x -C src/$r; done
lib() {  # lib NAME COMMIT CLANG OPTIONS...
  local n=$1 c=$2 v=$3; shift 3
  cmake -S src/$c -B b/$n $X -DCMAKE_C_COMPILER=clang-$v -DCMAKE_CXX_COMPILER=clang++-$v -DBUILD_SHARED_LIBS=ON -DPFFFT_BUILD_BENCHMARKS=OFF "$@" > b/$n.log 2>&1
  cmake --build b/$n --target PFFFT >> b/$n.log 2>&1 || { tail -30 b/$n.log; exit 1; }
  cp -L $(find b/$n -name 'libpffft.so' | head -1) bin/$n.so
}
for v in 19 23; do
  sc="-DTARGET_C_ARCH=rv64gc -DTARGET_CXX_ARCH=rv64gc -DPFFFT_USE_SIMD=OFF -DPFFFT_SIMD_VARIANTS_FILE="
  ve="-DTARGET_C_ARCH=rv64gcv_zvl256b -DTARGET_CXX_ARCH=rv64gcv_zvl256b"
  lib s-A$v $B $v $sc & lib s-B$v $S $v $sc & lib v-A$v $B $v $ve & lib v-B$v $T $v $ve & 
  for j in $(jobs -p); do wait $j; done
  cp bin/s-A$v.so bin/s-C$v.so; cp bin/v-A$v.so bin/v-C$v.so  # the same library twice: the control
done
cmake -S . -B b/h $X -DCMAKE_C_COMPILER=clang-19 -DCMAKE_CXX_COMPILER=clang++-19 -DTARGET_C_ARCH=none -DTARGET_CXX_ARCH=none -DPFFFT_BUILD_BENCHMARKS=ON -DPFFFT_USE_BENCH_FFTW=OFF > b/h.log 2>&1
cmake --build b/h --target bench_fft >> b/h.log 2>&1 || { tail -30 b/h.log; exit 1; }
cp $(find b/h -name bench_fft -type f) bin/; ls -l bin
