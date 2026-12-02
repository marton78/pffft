# The SIMD variants of 32-bit Arm builds that dispatch at run time
# (src/pffft_dispatch.h), in order of preference: each CPU runs the last one
# it can. Lines as in src/variants/x86_64.cmake, which says what each
# column holds; here the CPU features are the PF_ARM_* bits of
# src/pf_cpu_features.h, and only GCC and Clang have flags (MSVC for 32-bit
# Arm always targets NEON).
#
# Only builds for an operating system that reports the CPU's features
# (Linux, Android, FreeBSD) dispatch.
#
# The baseline of a hard-float distribution's compiler is VFP without NEON
# (Debian and Ubuntu armhf: ARMv7-A with VFPv3-D16; Raspberry Pi OS: ARMv6
# with VFPv2): pffft's 4xScalar code. NEON runs float only: there is no
# 32-bit NEON backend for double. A soft-float compiler (armel) does not
# take the flags (no NEON with that ABI): its build does not dispatch.

#             id                precisions requires                            GCC/Clang
pffft_variant(armv7_neon        f32        "PF_ARM_V7|PF_ARM_NEON"             "-march=armv7-a -mfpu=neon")
# NEON with VFPv4's fused multiply-add (vfmaq instead of vmlaq), for the CPUs
# that have it (Cortex-A7, A15, A17, and ARMv8 CPUs in AArch32): no faster
# than armv7_neon where it was measured (Raspberry Pi 2, within 0.6%)
# pffft_variant(armv7_neon_vfpv4 f32       "PF_ARM_V7|PF_ARM_NEON|PF_ARM_VFPV4" "-march=armv7-a -mfpu=neon-vfpv4")
