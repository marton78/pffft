# The SIMD variants of a build that dispatches at run time
# (src/pffft_dispatch.h), in order of preference: each CPU runs the last one
# it can. cmake/simd_dispatch.cmake reads this file, or the one
# PFFFT_SIMD_VARIANTS_FILE names (empty: no dispatch); a build by hand
# follows it (README, "Building by hand"). One line per variant:
#
#   pffft_variant(<id> <requires> <GCC/Clang flags> <MSVC flags> [<clang-cl flags>])
#
#   id        letters, digits and _, not a predefined macro (linux, unix);
#             its sources are src/variants/<id>_f32.c
#             and <id>_f64.c (one line each: #include "../pffft.c", or
#             "../pffft_double.c"), its functions pffft_<id>_..., its name
#             the backend's, then the id (AVX/x86_64_v3)
#   requires  the CPU features it needs, as the PF_X86_* bits of
#             src/pf_cpu_features.h joined with |, psABI levels and single
#             features alike (PF_X86_V3|PF_X86_AVX512F): the CPU must have
#             all of them. It must name every feature the flags enable,
#             those they imply included (-mavx -mfma enables SSE3 to SSE4.2
#             and POPCNT too), and the flags must enable none that pffft
#             does not detect: such a variant warns when compiled and runs
#             only where the baseline's flags enable the same.
#   flags     with GCC and Clang; with MSVC (and clang-cl, unless it has its
#             own: clang-cl's /arch:AVX512 enables PREFETCHW too, which pffft
#             does not detect)
#
# What a line makes CMake do (cmake/simd_dispatch.cmake), unless the compiler
# does not take the flags or its own flags enable <requires> already:
#   compile src/variants/<id>_f32.c and _f64.c with the flags and
#     -DPFFFT_VARIANT_ID=<id>, right after pffft.c and pffft_double.c;
#   define PFFFT_VARIANT_<k>=<id> (k: its place among the variants built)
#     and PFFFT_REQUIRES_<id>=<requires> for every source of the library.
# A build by hand does the same (README, "Building by hand").

#             id         requires   GCC/Clang          MSVC            clang-cl
pffft_variant(x86_64_v3  PF_X86_V3  "-march=x86-64-v3" "/arch:AVX2")
# AVX-512: no faster than x86_64_v3 where it was measured
# pffft_variant(x86_64_v4 PF_X86_V4 "-march=x86-64-v4" "/arch:AVX512" "/arch:AVX512 -mno-prfchw")
