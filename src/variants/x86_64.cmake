# The SIMD variants of x86-64 builds that dispatch at run time
# (src/dispatch/pffft_dispatch.h), in order of preference: each CPU runs the last one
# it can. cmake/simd_dispatch.cmake reads the table of the target's
# architecture (src/variants/<architecture>.cmake), or the one
# PFFFT_SIMD_VARIANTS_FILE names (empty: no dispatch); a build by hand
# follows it (docs/platforms.md, "Several variants by hand"). One line per
# variant:
#
#   pffft_variant(<id> <precisions> <requires> <GCC/Clang flags> [<clang-cl flags>])
#
#   id          letters, digits and _, not a predefined macro (linux, unix);
#               its functions pffft_<id>_... and pffftd_<id>_..., its name
#               the backend's, then the id (AVX/x86_64_v3)
#   precisions  f32, f64 or f32,f64: the precisions it has, each with its
#               source src/variants/<id>_f32.cpp or <id>_f64.cpp (one line:
#               #include "../pffft_f32.cpp", or "../pffft_f64.cpp") and its
#               self-test src/variants/selftest_<id>_f32.cpp or
#               selftest_<id>_f64.cpp. A precision it lacks runs its other
#               variants only.
#   requires    the CPU features it needs, as the PF_X86_* bits of
#               src/cpu_features/x86.h joined with |, psABI levels and single
#               features alike (PF_X86_V3|PF_X86_AVX512F): the CPU must have
#               all of them. It must name every feature the flags enable,
#               those they imply included (-mavx -mfma enables SSE3 to SSE4.2
#               and POPCNT too), and the flags must enable none that pffft
#               does not detect: such a variant warns when compiled and runs
#               only where the baseline's flags enable the same.
#   flags       with GCC and Clang; with clang-cl (/arch:AVX512 enables
#               PREFETCHW too, which pffft does not detect, hence its
#               -mno-prfchw). A compiler without flags leaves the variant
#               out.
#
# What a line makes CMake do (cmake/simd_dispatch.cmake), unless the compiler
# does not take the flags or its own flags enable <requires> already:
#   compile its sources with the flags and -DPFFFT_VARIANT_ID=<id>, right
#     after pffft_f32.cpp or pffft_f64.cpp and its self-test;
#   add it to the lists PFFFT_F32_VARIANTS and PFFFT_F64_VARIANTS of the header
#     pffft_variants.h, which CMake writes, and define PFFFT_REQUIRES_<id> as
#     (<requires>) there. src/dispatch/pffft_dispatch.h explains this header.

# x86_64_v4, double precision only: complex transforms with eight lanes of
# 512 bits (src/simd/pf_avx512_f64.h), the rest four-lane with AVX-512's 32
# registers. It requires AVX512-VBMI2 too, which its flags need not enable
# (PF_X86_RUNTIME_ONLY): Intel from Ice Lake on and AMD from Zen 4 on have
# it, not Skylake-SP and Cascade Lake, whose clock drops under 512-bit load.
# Not for single precision, where AVX-512 is no faster than x86_64_v3
# (docs/platforms.md). A table with it has f32,f64 on that line.
#             id         precisions requires                     GCC/Clang          clang-cl
pffft_variant(x86_64_v3  f32,f64    PF_X86_V3                    "-march=x86-64-v3" "/arch:AVX2")
pffft_variant(x86_64_v4  f64        PF_X86_V4|PF_X86_AVX512VBMI2 "-march=x86-64-v4" "/arch:AVX512 -mno-prfchw")
