# The SIMD variants of 64-bit RISC-V builds that dispatch at run time
# (src/pffft_dispatch.h), in order of preference: each CPU runs the last one
# it can. Lines as in src/variants/x86_64.cmake, which says what each
# column holds; here the CPU features are the PF_RV_* bits of
# src/cpu_features/rv64.h, and only GCC and Clang have flags.
#
# Only builds for Linux (and Android), whose kernel reports the CPU's
# features (riscv_hwprobe), dispatch.
#
# The baseline of a distribution's compiler for RV64GC (Debian, Ubuntu
# before 25.10, Fedora) has no vector extension: pffft's 4xScalar code.
# Toolchains for the RVA23 profile (Ubuntu 25.10 and later) enable V
# already: their builds use the RVV backend without dispatch. GCC before
# 14 compiles the RVV backend to scalar code: its builds leave the variant
# out.
#
# -march replaces the baseline's: the variant has RV64GC and V, nothing of
# the baseline beyond them (Zba, Zbb, ...), and no minimum vector length
# above V's 128 bits (zvl256b would fail where VLEN is 128).

#             id      precisions requires             GCC/Clang
pffft_variant(rv64_v  f32,f64    "PF_RV_GC|PF_RV_V"   "-march=rv64gcv")
