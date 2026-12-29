/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* Internal: the instruction sets that the CPU and the operating system
   give a program, for choosing among the SIMD variants built in. Static
   functions and macros only, valid C99 and C++, so that other sources of
   the project (tests/test_cpu_features.c) can include it too.

   The architecture built has its file in src/cpu_features/, with its
   feature bits, how the compiler's flags enable them and how the CPU
   reports them:
     x86.h    x86 and x86-64: PF_X86_*, pf_x86_features() (cpuid)
     arm32.h  32-bit Arm: PF_ARM_*, pf_arm_features() (AT_HWCAP)
     rv64.h   64-bit RISC-V: PF_RV_*, pf_rv_features() (riscv_hwprobe)
     ppc.h    PowerPC, 32- and 64-bit: PF_PPC_*, pf_ppc_features() (AT_HWCAP)
   This header includes that file only, and gives it common names:
   pf_cpu_features() is the detection of the architecture built (defined
   where there is one, as PF_CPU_DETECTS), PF_CPU_COMPILED and
   PF_CPU_COMPILED_OTHER its features that the compiler's flags enable, as
   its bits and as the features pffft does not detect (both 0 on other
   architectures, which have no SIMD variants), PF_CPU_RUNTIME_ONLY those
   that a variant may require without its flags enabling them (x86:
   PF_X86_RUNTIME_ONLY; 0 elsewhere).

   x86 detects unless the includer needs the bits only
   (PF_CPU_FEATURES_NO_DETECT); elsewhere detection imports a function of
   the C library, so only where the includer asks for it
   (PF_CPU_FEATURES_ARM_DETECT, PF_CPU_FEATURES_RISCV_DETECT,
   PF_CPU_FEATURES_PPC_DETECT). */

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

#ifndef PF_CPU_RUNTIME_ONLY /* no feature of the architecture is detected only */
#  define PF_CPU_RUNTIME_ONLY 0u
#endif

#endif /* PF_CPU_FEATURES_H */
