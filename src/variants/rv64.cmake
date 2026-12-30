# The SIMD variants of 64-bit RISC-V builds that dispatch at run time
# (src/dispatch/pffft_dispatch.h), in order of preference: each CPU runs the last one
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
# already: their baseline is the RVV backend, and rv64_v256 the only variant.
# GCC before 14 compiles the RVV backend to scalar code: its builds leave the
# variants out.
#
# -march replaces the baseline's: the variants have RV64GC and V, nothing of
# the baseline beyond them (Zba, Zbb, ...). rv64_v works with every vector
# length (VLEN), from V's minimum of 128 bits on. rv64_v256 is for CPUs with
# VLEN 256 or more, and fails where VLEN is 128. There, four doubles or eight
# floats fit into one register: many transforms of floats run with eight
# lanes. The other float transforms have the source code of rv64_v, but the
# compiler makes better code. docs/platforms.md has the gains. No variant
# assumes a VLEN above 256, as pffft has at most eight lanes of floats.
#
# rv64_v has no code for double. Each vector would take two registers of 128
# bits. On the K1 such code hardly beats the baseline: it is 38% slower with
# GCC 14, 4% faster with GCC 15, and 2% faster with Clang 19.

#             id         precisions requires                             GCC/Clang
pffft_variant(rv64_v     f32        "PF_RV_GC|PF_RV_V"                   "-march=rv64gcv")
pffft_variant(rv64_v256  f32,f64    "PF_RV_GC|PF_RV_V|PF_RV_VLEN256"     "-march=rv64gcv_zvl256b")
