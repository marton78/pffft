/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* 32-bit Arm (not AArch64), for pf_cpu_features.h, which includes this
   file there. Other code includes that one.

   pf_arm_features() returns PF_ARM_* bits, from the kernel's AT_HWCAP
   (Linux and Android 4.3 and later through getauxval(), FreeBSD 12 and
   later through elf_aux_info()); 0 elsewhere. */

#ifndef PF_CPU_FEATURES_ARM32_H
#define PF_CPU_FEATURES_ARM32_H

/* the hardware capabilities that the kernel passes. Only where the
   includer asks for it (PF_CPU_FEATURES_ARM_DETECT): the call imports a
   function of the C library, and a new import in an ELF shared library
   moves all of its code. */
#if defined(PF_CPU_FEATURES_ARM_DETECT) && !defined(PF_CPU_FEATURES_NO_DETECT)
#  if defined(__linux__) && (!defined(__ANDROID__) || __ANDROID_API__ >= 18) /* glibc 2.16, musl, Android 4.3 */
#    include <sys/auxv.h>
#    define PF_ARM_HWCAP 1
static unsigned long pf_arm_hwcap(void) { return getauxval(AT_HWCAP); }
#  elif defined(__FreeBSD__) && __FreeBSD__ >= 12
#    include <sys/auxv.h>
#    define PF_ARM_HWCAP 1
static unsigned long pf_arm_hwcap(void) {
  unsigned long h = 0;
  return elf_aux_info(AT_HWCAP, &h, sizeof h) == 0 ? h : 0;
}
#  endif /* elsewhere: no detection, the baseline only */
#endif

/* 32-bit Arm feature bits (AArch64 has NEON always). A set of features
   joins them with |, as a SIMD variant's requirements do
   (src/variants/armv7.cmake). The positions in AT_HWCAP are the Linux
   kernel's (arch/arm/include/uapi/asm/hwcap.h; FreeBSD uses the same). */
#define PF_ARM_V7    (1u << 0) /* ARMv7-A or later: implied by VFPv3 (HWCAP bit 13) or NEON */
#define PF_ARM_NEON  (1u << 1) /* HWCAP bit 12, Advanced SIMD (with 32 double registers) */
#define PF_ARM_VFPV4 (1u << 2) /* HWCAP bit 16: fused multiply-add, half-precision conversion */

/* The 32-bit Arm features that the compiler's flags let it use, as
   PF_X86_COMPILED and PF_X86_COMPILED_OTHER do for x86: PF_ARM_COMPILED,
   as PF_ARM_* bits, and PF_ARM_COMPILED_OTHER, those that pffft does not
   detect, one bit each: ARMv8 (AArch32), CRC32, the crypto instructions,
   hardware division (ARMv7VE, -mcpu=cortex-a7 or -a15), and half-precision
   conversion without VFPv4 (-mfpu=neon-fp16). */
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
static unsigned pf_arm_features(void) {
  unsigned long h = pf_arm_hwcap();
  unsigned f = 0;
  if (h & (1ul << 12)) f |= PF_ARM_NEON;
  if (h & (1ul << 16)) f |= PF_ARM_VFPV4;
  if (h & ((1ul << 12) | (1ul << 13) | (1ul << 16))) f |= PF_ARM_V7; /* NEON, VFPv3, VFPv4 */
  return f;
}
#endif

#endif /* PF_CPU_FEATURES_ARM32_H */
