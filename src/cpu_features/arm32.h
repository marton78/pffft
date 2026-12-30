/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The CPU features of 32-bit Arm. `pf_cpu_features.h` includes this file on 32-bit Arm, and
explains the names that all architectures have in common. Other code includes `pf_cpu_features.h`,
and not this file.

The kernel tells each program the features of the CPU, as the bits of the number AT_HWCAP.
`pf_arm_features()` reads this number by a function of the C library: `getauxval()` on Linux and on
Android 4.3 and later, `elf_aux_info()` on FreeBSD 12 and later. On other systems there is no such
function here, and pffft runs the baseline.
*/

#ifndef PF_CPU_FEATURES_ARM32_H
#define PF_CPU_FEATURES_ARM32_H

/*
The function that reads AT_HWCAP exists only if the including file defines
PF_CPU_FEATURES_ARM_DETECT. The reason is that the function calls the C library. Each new function
that a shared library for ELF imports moves all code of the library to other addresses.
*/
#if defined(PF_CPU_FEATURES_ARM_DETECT) && !defined(PF_CPU_FEATURES_NO_DETECT)
#  if defined(__linux__) && (!defined(__ANDROID__) || __ANDROID_API__ >= 18) /* glibc 2.16, musl, Android 4.3 */
#    include <sys/auxv.h>
#    define PF_ARM_HWCAP 1
/**
Reads the features that the kernel reports.
@returns  AT_HWCAP
*/
static unsigned long pf_arm_hwcap(void) { return getauxval(AT_HWCAP); }
#  elif defined(__FreeBSD__) && __FreeBSD__ >= 12
#    include <sys/auxv.h>
#    define PF_ARM_HWCAP 1
static unsigned long pf_arm_hwcap(void) {
  unsigned long h = 0;
  return elf_aux_info(AT_HWCAP, &h, sizeof h) == 0 ? h : 0;
}
#  endif /* other systems: no detection, so pffft runs the baseline */
#endif

/*
The features of 32-bit Arm. (64-bit Arm always has NEON.) Several features are written with |
between them, for example the requirements of a variant in src/variants/armv7.cmake. The positions
of the bits in AT_HWCAP come from the Linux kernel (arch/arm/include/uapi/asm/hwcap.h). FreeBSD uses
the same positions.
*/
#define PF_ARM_V7    (1u << 0) /* ARMv7-A or later. AT_HWCAP does not say this directly. */
#define PF_ARM_NEON  (1u << 1) /* NEON, with 32 registers of 64 bits: AT_HWCAP bit 12 */
#define PF_ARM_VFPV4 (1u << 2) /* FMA, conversion of half precision: AT_HWCAP bit 16 */

/*
The features that the flags of the compiler enable, by the macros that the compiler defines:

- PF_ARM_COMPILED has the bits from above.
- PF_ARM_COMPILED_OTHER is for features that pffft does not detect: ARMv8 (AArch32), CRC32, the
  instructions for cryptography, division of integers (ARMv7VE, -mcpu=cortex-a7 or
  -mcpu=cortex-a15), and conversion of half precision without VFPv4 (-mfpu=neon-fp16). pffft cannot
  tell whether a CPU has such a feature. So if the flags of a variant enable one that the flags of
  the baseline do not enable, a library with runtime dispatch never runs this variant. The bits
  count from 0 again and are different from those above, so the two numbers must not be mixed.

Each PF_AC_... and PF_AO_... below is one of these bits, or 0 if the flags do not enable the
feature.
*/
#if defined(__ARM_ARCH) && __ARM_ARCH >= 7 && (!defined(__ARM_ARCH_PROFILE) || __ARM_ARCH_PROFILE == 'A')
#  define PF_AC_V7 PF_ARM_V7
#else
#  define PF_AC_V7 0u
#endif

#if defined(__ARM_NEON)
#  define PF_AC_NEON PF_ARM_NEON
#else
#  define PF_AC_NEON 0u
#endif

#if defined(__ARM_FEATURE_FMA)
#  define PF_AC_VFPV4 PF_ARM_VFPV4
#else
#  define PF_AC_VFPV4 0u
#endif
#define PF_ARM_COMPILED (PF_AC_V7 | PF_AC_NEON | PF_AC_VFPV4)
#if defined(__ARM_ARCH) && __ARM_ARCH >= 8
#  define PF_AO_V8 (1u << 0)
#else
#  define PF_AO_V8 0u
#endif

#if defined(__ARM_FEATURE_CRC32)
#  define PF_AO_CRC32 (1u << 1)
#else
#  define PF_AO_CRC32 0u
#endif

#if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES) || defined(__ARM_FEATURE_SHA2)
#  define PF_AO_CRYPTO (1u << 2)
#else
#  define PF_AO_CRYPTO 0u
#endif

#if defined(__ARM_FEATURE_IDIV)
#  define PF_AO_IDIV (1u << 3)
#else
#  define PF_AO_IDIV 0u
#endif

#if defined(__ARM_FP) && (__ARM_FP & 2) && !defined(__ARM_FEATURE_FMA)
#  define PF_AO_FP16 (1u << 4)
#else
#  define PF_AO_FP16 0u
#endif
#define PF_ARM_COMPILED_OTHER (PF_AO_V8 | PF_AO_CRC32 | PF_AO_CRYPTO | PF_AO_IDIV | PF_AO_FP16)

#if defined(PF_ARM_HWCAP)
/**
Detects the features of the CPU.
@returns  the PF_ARM_... bits of the features that a program can use

Each call asks again. The library stores the result, see cpu_get() in src/pffft_common.c.
*/
static unsigned pf_arm_features(void) {
  unsigned long h = pf_arm_hwcap();
  unsigned f = 0;
  if (h & (1ul << 12)) f |= PF_ARM_NEON;
  if (h & (1ul << 16)) f |= PF_ARM_VFPV4;
  /* NEON, VFPv3 (bit 13) and VFPv4 need ARMv7 */
  if (h & ((1ul << 12) | (1ul << 13) | (1ul << 16))) f |= PF_ARM_V7;
  return f;
}
#endif

#endif /* PF_CPU_FEATURES_ARM32_H */
