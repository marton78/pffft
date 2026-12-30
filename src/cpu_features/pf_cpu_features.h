/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief Says which instruction sets a program can use on the CPU that runs it, and which the compiler
can use.

With runtime dispatch, a library chooses the variant that it runs by the features of the CPU. The
features of the compiler are for a test: the flags of a variant should enable what the variant
requires, and nothing else. A feature is an instruction set, or a part of one. Each feature that
pffft can detect is one bit of an unsigned int.

There is one file for each architecture. It has the bits of the features, the features that the
flags of the compiler enable, and a function that asks the CPU or the operating system for the
features of the CPU:

    x86.h     x86 and x86-64: PF_X86_*, pf_x86_features() (by the instruction cpuid)
    arm32.h   32-bit Arm: PF_ARM_*, pf_arm_features() (AT_HWCAP)
    rv64.h    64-bit RISC-V: PF_RV_*, pf_rv_features() (riscv_hwprobe)
    ppc.h     PowerPC, 32 and 64 bits: PF_PPC_*, pf_ppc_features() (AT_HWCAP)

Other code includes this header. This header includes the file for the architecture of the build,
and gives common names to what is in it:

    PF_CPU_DETECTS          is defined if the build has the function pf_cpu_features()
    pf_cpu_features()       returns the features that a program can use on this CPU
    PF_CPU_COMPILED         the features that the flags of the compiler enable
    PF_CPU_COMPILED_OTHER   the features that the flags enable but that pffft cannot detect. Each
                            architecture has bits of its own for this number. They are different
                            from the bits of the other macros. A variant with such a feature runs
                            only if the flags of the baseline enable the feature, too.
    PF_CPU_RUNTIME_ONLY     the features that a variant can require although its flags do not enable
                            them. Only x86 has such features.

Architectures without runtime dispatch have no features here: the last three macros are 0.

**When the header has the function.** On x86, the function is there, except if the including file
defines `PF_CPU_FEATURES_NO_DETECT` because it needs only the bits. On the other architectures, the
function calls the C library. So it is there only if the including file defines
`PF_CPU_FEATURES_ARM_DETECT`, `PF_CPU_FEATURES_RISCV_DETECT` or `PF_CPU_FEATURES_PPC_DETECT`.
`arm32.h` says why.

The files have only static functions and macros, in C99 that is also valid C++. So tests such as
`tests/test_cpu_features.c` can include them, too.
*/

#ifndef PF_CPU_FEATURES_H
#define PF_CPU_FEATURES_H

#if defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86)
#  include "x86.h" /* IWYU pragma: export */
#  define PF_CPU_COMPILED PF_X86_COMPILED
#  define PF_CPU_COMPILED_OTHER PF_X86_COMPILED_OTHER
#  define PF_CPU_RUNTIME_ONLY PF_X86_RUNTIME_ONLY
#  if defined(PF_X86_CPUID)
#    define PF_CPU_DETECTS 1
#    define pf_cpu_features() pf_x86_features()
#  endif
#elif defined(__arm__) && !defined(__aarch64__)
#  include "arm32.h" /* IWYU pragma: export */
#  define PF_CPU_COMPILED PF_ARM_COMPILED
#  define PF_CPU_COMPILED_OTHER PF_ARM_COMPILED_OTHER
#  if defined(PF_ARM_HWCAP)
#    define PF_CPU_DETECTS 1
#    define pf_cpu_features() pf_arm_features()
#  endif
#elif defined(__riscv) && defined(__riscv_xlen) && __riscv_xlen == 64
#  include "rv64.h" /* IWYU pragma: export */
#  define PF_CPU_COMPILED PF_RV_COMPILED
#  define PF_CPU_COMPILED_OTHER PF_RV_COMPILED_OTHER
#  if defined(PF_RV_HWPROBE)
#    define PF_CPU_DETECTS 1
#    define pf_cpu_features() pf_rv_features()
#  endif
#elif defined(__powerpc__) || defined(__powerpc64__) || defined(__PPC__) || defined(__ppc__) || defined(__ppc64__)
#  include "ppc.h" /* IWYU pragma: export */
#  define PF_CPU_COMPILED PF_PPC_COMPILED
#  define PF_CPU_COMPILED_OTHER PF_PPC_COMPILED_OTHER
#  if defined(PF_PPC_HWCAP)
#    define PF_CPU_DETECTS 1
#    define pf_cpu_features() pf_ppc_features()
#  endif
#else
#  define PF_CPU_COMPILED 0u
#  define PF_CPU_COMPILED_OTHER 0u
#endif

#ifndef PF_CPU_RUNTIME_ONLY /* the architecture has no such features */
#  define PF_CPU_RUNTIME_ONLY 0u
#endif

#endif /* PF_CPU_FEATURES_H */
