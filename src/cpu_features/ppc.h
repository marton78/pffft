/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The CPU features of PowerPC, 32 and 64 bits. `pf_cpu_features.h` includes this file on
PowerPC, and explains the names that all architectures have in common. Other code includes
`pf_cpu_features.h`, and not this file.

The kernel tells each program the features of the CPU, as the bits of the number AT_HWCAP.
`pf_ppc_features()` reads this number by a function of the C library: `getauxval()` on Linux,
`elf_aux_info()` on FreeBSD 12 and later. On other systems there is no such function here, and pffft
runs the baseline.
*/

#ifndef PF_CPU_FEATURES_PPC_H
#define PF_CPU_FEATURES_PPC_H

/*
The function that reads AT_HWCAP exists only if the including file defines
PF_CPU_FEATURES_PPC_DETECT. The reason is that the function calls the C library. Each new function
that a shared library for ELF imports moves all code of the library to other addresses.
*/
#if defined(PF_CPU_FEATURES_PPC_DETECT) && !defined(PF_CPU_FEATURES_NO_DETECT)
#  if defined(__linux__) /* glibc 2.16, musl */
#    include <sys/auxv.h>
#    define PF_PPC_HWCAP 1
/**
Reads the features that the kernel reports.
@returns  AT_HWCAP
*/
static unsigned long pf_ppc_hwcap(void) { return getauxval(AT_HWCAP); }
#  elif defined(__FreeBSD__) && __FreeBSD__ >= 12
#    include <sys/auxv.h>
#    define PF_PPC_HWCAP 1
static unsigned long pf_ppc_hwcap(void) {
  unsigned long h = 0;
  return elf_aux_info(AT_HWCAP, &h, sizeof h) == 0 ? h : 0;
}
#  endif /* other systems: no detection, so pffft runs the baseline */
#endif

/*
The features of PowerPC. Several features are written with | between them, for example the
requirements of a variant in src/variants/ppc.cmake. The position of the bit in AT_HWCAP comes from
the Linux kernel (PPC_FEATURE_HAS_ALTIVEC in arch/powerpc/include/uapi/asm/cputable.h). FreeBSD uses
the same position.
*/
#define PF_PPC_ALTIVEC (1u << 0) /* AltiVec (VMX), vectors of 128 bits: AT_HWCAP bit 28 */

/*
The features that the flags of the compiler enable, by the macros that the compiler defines:

- PF_PPC_COMPILED has the bit from above, or 0.
- PF_PPC_COMPILED_OTHER is for features that pffft does not detect. pffft cannot tell whether a CPU
  has such a feature. So if the flags of a variant enable one that the flags of the baseline do not
  enable, a library with runtime dispatch never runs this variant. The bits count from 0 again and
  are different from those above, so the two numbers must not be mixed. There are two bits:

    PF_PO_VSX   VSX, and the vector extensions of POWER8 and later, which need VSX
    PF_PO_ISA   instructions that some CPUs with AltiVec do not have

PF_PO_ISA is for the instructions of POWER5 and later, which the PowerPC 970 does not have. In a
32-bit build, it is also for the instructions of POWER4 and of the 970 (fsqrt, the instructions for
64 bits). The 32-bit PowerPC 7400 and its successors do not have those.
*/
#if defined(__ALTIVEC__) || defined(__VEC__)
#  define PF_PPC_COMPILED PF_PPC_ALTIVEC
#else
#  define PF_PPC_COMPILED 0u
#endif

#if defined(__VSX__) || defined(__POWER8_VECTOR__) || defined(__POWER9_VECTOR__) || defined(__MMA__) || \
    defined(__CRYPTO__) || defined(__HTM__)
#  define PF_PO_VSX (1u << 0)
#else
#  define PF_PO_VSX 0u
#endif

#if defined(_ARCH_PWR5) || \
    (!defined(__powerpc64__) && (defined(_ARCH_PWR4) || defined(_ARCH_PPCSQ) || defined(_ARCH_PPC64)))
#  define PF_PO_ISA (1u << 1)
#else
#  define PF_PO_ISA 0u
#endif
#define PF_PPC_COMPILED_OTHER (PF_PO_VSX | PF_PO_ISA)

#if defined(PF_PPC_HWCAP)
/**
Detects the features of the CPU.
@returns  PF_PPC_ALTIVEC if a program can use AltiVec, otherwise 0

Each call asks again. The library stores the result, see cpu_get() in src/pffft_common.c.
*/
static unsigned pf_ppc_features(void) {
  return (pf_ppc_hwcap() & (1ul << 28)) ? PF_PPC_ALTIVEC : 0u;
}
#endif

#endif /* PF_CPU_FEATURES_PPC_H */
