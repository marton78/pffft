#!/bin/bash
# build-boards.sh: pffft for boards without vectors, by GCC and by Clang, and a bench_fft that loads libraries. To bin/.
set -euo pipefail
mkdir -p bin b
S="-G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_SYSTEM_NAME=Linux -DCMAKE_SYSTEM_PROCESSOR=riscv64 -DPFFFT_BUILD_TESTS=OFF -DPFFFT_BUILD_EXAMPLES=OFF"
G="-DCMAKE_C_COMPILER=riscv64-linux-gnu-gcc-14 -DCMAKE_CXX_COMPILER=riscv64-linux-gnu-g++-14"
C="-DCMAKE_C_COMPILER=clang-19 -DCMAKE_CXX_COMPILER=clang++-19 -DCMAKE_C_COMPILER_TARGET=riscv64-linux-gnu -DCMAKE_CXX_COMPILER_TARGET=riscv64-linux-gnu"
so() { cmake -S . -B b/$1 $S $2 -DTARGET_C_ARCH=rv64gc -DTARGET_CXX_ARCH=rv64gc -DBUILD_SHARED_LIBS=ON -DPFFFT_BUILD_BENCHMARKS=OFF && cmake --build b/$1 --target PFFFT && cp -L $(find b/$1 -name libpffft.so | head -1) bin/$1.so; }
so gcc "$G" > b/gcc.log 2>&1 || { tail -40 b/gcc.log; exit 1; }
so clang "$C" > b/clang.log 2>&1 || { tail -40 b/clang.log; exit 1; }
cmake -S . -B b/h $S $G -DTARGET_C_ARCH=none -DTARGET_CXX_ARCH=none -DPFFFT_BUILD_BENCHMARKS=ON -DPFFFT_USE_BENCH_FFTW=OFF > b/h.log 2>&1; cmake --build b/h --target bench_fft >> b/h.log 2>&1 || { tail -40 b/h.log; exit 1; }
cp $(find b/h -name bench_fft -type f) bin/bench-lib; ls -l bin
