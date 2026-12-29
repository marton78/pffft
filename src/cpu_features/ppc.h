/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* PowerPC, 32- and 64-bit, for pf_cpu_features.h, which includes this
   file there. Other code includes that one.

   pf_ppc_features() returns PF_PPC_* bits, from the kernel's AT_HWCAP
   (Linux through getauxval(), FreeBSD 12 and later through
   elf_aux_info()); 0 elsewhere. */

#ifndef PF_CPU_FEATURES_PPC_H
#define PF_CPU_FEATURES_PPC_H

/* the hardware capabilities that the kernel passes, as on 32-bit Arm only
   where the includer asks for it (PF_CPU_FEATURES_PPC_DETECT) */
#if defined(PF_CPU_FEATURES_PPC_DETECT) && !defined(PF_CPU_FEATURES_NO_DETECT)
#  if defined(__linux__) /* glibc 2.16, musl */
#    include <sys/auxv.h>
#    define PF_PPC_HWCAP 1
static unsigned long pf_ppc_hwcap(void) { return getauxval(AT_HWCAP); }
#  elif defined(__FreeBSD__) && __FreeBSD__ >= 12
#    include <sys/auxv.h>
#    define PF_PPC_HWCAP 1
static unsigned long pf_ppc_hwcap(void) {
  unsigned long h = 0;
  return elf_aux_info(AT_HWCAP, &h, sizeof h) == 0 ? h : 0;
}
#  endif /* elsewhere: no detection, the baseline only */
#endif

/* PowerPC feature bits. A set of features joins them with |, as a SIMD
   variant's requirements do (src/variants/ppc.cmake). The position in
   AT_HWCAP is the Linux kernel's (PPC_FEATURE_HAS_ALTIVEC,
   arch/powerpc/include/uapi/asm/cputable.h; FreeBSD uses the same). */
#define PF_PPC_ALTIVEC (1u << 0) /* HWCAP bit 28: AltiVec (VMX), the 128-bit vector unit */

/* The PowerPC features that the compiler's flags let it use, as for x86:
   PF_PPC_COMPILED, as PF_PPC_* bits, and PF_PPC_COMPILED_OTHER, those that
   pffft does not detect, one bit per group: VSX and the vector extensions
   of POWER8 and later (which need VSX), and instructions that some CPUs
   with AltiVec lack, those of the POWER5 and later processors (the
   PowerPC 970 has AltiVec, but not them); on 32-bit PowerPC already
   those of the POWER4 and the 970 (fsqrt, the 64-bit instructions),
   which the 32-bit PowerPC 7400 and its successors lack. */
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
static unsigned pf_ppc_features(void) {
  return (pf_ppc_hwcap() & (1ul << 28)) ? PF_PPC_ALTIVEC : 0u;
}
#endif

#endif /* PF_CPU_FEATURES_PPC_H */
