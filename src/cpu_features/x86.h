/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The CPU features of x86 and x86-64. `pf_cpu_features.h` includes this file on x86, and
explains the names that all architectures have in common. Other code includes `pf_cpu_features.h`,
and not this file.

`pf_x86_features()` asks the CPU with the instruction cpuid. It sets the bit of a feature only if a
program can use the instructions. For AVX and AVX-512, the CPU alone is not enough: the operating
system must save the registers when it switches between programs. The CPU says in the register XCR0
which registers the system saves.

- AVX, AVX2, FMA and F16C need the 256-bit registers (YMM): bits 1 and 2 of XCR0.
- AVX-512 also needs the 512-bit registers (ZMM) and the mask registers: bits 5 to 7 of XCR0. macOS
  is different. It sets these bits for a thread only when the thread first uses AVX-512. So on
  macOS, the function needs only the bits for AVX, as does the library compiler-rt of LLVM.

A variant can run only if the CPU has every single feature that the variant requires. It is not
enough to test the newest one. Virtual machines and emulators can report FMA or F16C without AVX, as
Docker on Apple Silicon does. And if a CPU has no BMI1 or no LZCNT, the program does not even stop:
the CPU runs the instructions tzcnt and lzcnt as bsf and bsr, which give other results.
*/

#ifndef PF_CPU_FEATURES_X86_H
#define PF_CPU_FEATURES_X86_H

/*
pf_cpuid() and pf_xgetbv0() do not exist in two cases:

- The including file defines PF_CPU_FEATURES_NO_DETECT, because it needs only the bits below.
- The build is for ARM64EC, which also defines _M_X64. There, cpuid would describe the emulated x86
  CPU.
*/
#if (defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86)) && \
    !defined(_M_ARM64EC) && !defined(PF_CPU_FEATURES_NO_DETECT)
#  if defined(_MSC_VER) /* clang-cl */
#    include <intrin.h>
#    include <immintrin.h> /* _xgetbv */
#    define PF_X86_CPUID 1
/**
Runs the instruction cpuid.
@param leaf  the number of the table to ask for
@param sub   the number of the part, for a leaf with several parts
@param r     the function writes the registers EAX, EBX, ECX and EDX to this array, in this order
*/
static void pf_cpuid(unsigned leaf, unsigned sub, unsigned r[4]) {
  int v[4];
  __cpuidex(v, (int)leaf, (int)sub);
  r[0] = (unsigned)v[0]; r[1] = (unsigned)v[1]; r[2] = (unsigned)v[2]; r[3] = (unsigned)v[3];
}
/**
Reads the register XCR0. This is possible only if cpuid reports OSXSAVE. Otherwise the program
crashes.
@returns  XCR0, which says which registers the operating system saves
*/
static unsigned long long pf_xgetbv0(void) { return _xgetbv(0); }
#  elif defined(__GNUC__) || defined(__clang__)
#    include <cpuid.h>
#    define PF_X86_CPUID 1
static void pf_cpuid(unsigned leaf, unsigned sub, unsigned r[4]) {
  __cpuid_count(leaf, sub, r[0], r[1], r[2], r[3]);
}
/*
The code has the bytes of the instruction xgetbv, because _xgetbv() of GCC and Clang needs the flag
-mxsave, and the baseline must not have this flag. Old assemblers do not know the name xgetbv.
*/
static unsigned long long pf_xgetbv0(void) {
  unsigned lo, hi;
  __asm__ __volatile__(".byte 0x0f, 0x01, 0xd0" : "=a"(lo), "=d"(hi) : "c"(0));
  return (unsigned long long)hi << 32 | lo;
}
#  endif /* other compilers: no detection, so pffft runs the baseline */
#endif

/*
The features of x86. Several features are written with | between them, for example the requirements
of a variant in src/variants/x86_64.cmake. The comment at each feature says where cpuid reports it:
the leaf, the register and the bit in this register. The positions come from the manual of Intel
(Software Developer's Manual, volume 2A, CPUID). The macros bit_... of cpuid.h have the same
positions.
*/
#define PF_X86_SSE3   (1u << 0)  /* leaf 1 ECX 0 */
#define PF_X86_SSSE3  (1u << 1)  /* leaf 1 ECX 9 */
#define PF_X86_SSE41  (1u << 2)  /* leaf 1 ECX 19 */
#define PF_X86_SSE42  (1u << 3)  /* leaf 1 ECX 20 */
#define PF_X86_POPCNT (1u << 4)  /* leaf 1 ECX 23 */
#define PF_X86_CX16   (1u << 5)  /* leaf 1 ECX 13, CMPXCHG16B */
#define PF_X86_LAHF   (1u << 6)  /* leaf 0x80000001 ECX 0, LAHF/SAHF in 64-bit mode */
#define PF_X86_AVX    (1u << 7)  /* leaf 1 ECX 28, only if the system saves the YMM registers */
#define PF_X86_FMA    (1u << 8)  /* leaf 1 ECX 12, only with PF_X86_AVX */
#define PF_X86_F16C   (1u << 9)  /* leaf 1 ECX 29, only with PF_X86_AVX */
#define PF_X86_MOVBE  (1u << 10) /* leaf 1 ECX 22 */
#define PF_X86_AVX2   (1u << 11) /* leaf 7.0 EBX 5, only with PF_X86_AVX */
#define PF_X86_BMI1   (1u << 12) /* leaf 7.0 EBX 3 */
#define PF_X86_BMI2   (1u << 13) /* leaf 7.0 EBX 8 */
#define PF_X86_LZCNT  (1u << 14) /* leaf 0x80000001 ECX 5 (ABM) */
#define PF_X86_AVX512F  (1u << 15) /* leaf 7.0 EBX 16, only if the system saves the ZMM registers */
#define PF_X86_AVX512DQ (1u << 16) /* leaf 7.0 EBX 17, the same condition */
#define PF_X86_AVX512CD (1u << 17) /* leaf 7.0 EBX 28, the same condition */
#define PF_X86_AVX512BW (1u << 18) /* leaf 7.0 EBX 30, the same condition */
#define PF_X86_AVX512VL (1u << 19) /* leaf 7.0 EBX 31, the same condition */
#define PF_X86_AVX512VBMI2 (1u << 20) /* leaf 7.0 ECX 6, the same condition */

/*
The levels of x86-64: the features that the compiler can use with -march=x86-64-v2, -march=x86-64-v3
and -march=x86-64-v4. The ABI of x86-64 (psABI) defines these levels. The first level, x86-64-v1,
has SSE2. Every x86-64 CPU has SSE2, so there is no bit for it.
*/
#define PF_X86_V2 (PF_X86_SSE3 | PF_X86_SSSE3 | PF_X86_SSE41 | PF_X86_SSE42 | PF_X86_POPCNT | \
                   PF_X86_CX16 | PF_X86_LAHF)

#define PF_X86_V3 (PF_X86_V2 | PF_X86_AVX | PF_X86_AVX2 | PF_X86_FMA | PF_X86_BMI1 | PF_X86_BMI2 | \
                   PF_X86_F16C | PF_X86_LZCNT | PF_X86_MOVBE)

#define PF_X86_V4 (PF_X86_V3 | PF_X86_AVX512F | PF_X86_AVX512DQ | PF_X86_AVX512CD | PF_X86_AVX512BW | \
                   PF_X86_AVX512VL)

/*
The features that a variant can require although its flags do not enable them (PF_CPU_RUNTIME_ONLY).
They tell older CPUs from newer ones. AVX512-VBMI2 is in the CPUs with AVX-512 from Ice Lake (Intel)
and Zen 4 (AMD) on. Skylake-SP and Cascade Lake have AVX-512 without AVX512-VBMI2. They reduce their
clock when they run 512-bit instructions.
*/
#define PF_X86_RUNTIME_ONLY PF_X86_AVX512VBMI2

/*
The features that the flags of the compiler enable in this translation unit, by the macros that the
compiler defines:

- PF_X86_COMPILED has the bits from above.
- PF_X86_COMPILED_OTHER is for features that pffft does not detect. If the flags enable one, the
  compiler can use its instructions anywhere in the code. pffft cannot tell whether a CPU has such a
  feature. So if the flags of a variant enable one that the flags of the baseline do not enable, a
  library with runtime dispatch never runs this variant. The bits count from 0 again and are
  different from those above, so the two numbers must not be mixed.

Both are constant expressions, also for #if. With runtime dispatch,
src/dispatch/pffft_dispatch_variant.hpp compares PF_X86_COMPILED of a variant with the requirements
of the variant, and stores both numbers. If PF_X86_COMPILED has a feature that is not in the
requirements, the variant runs only if the flags of the baseline enable this feature, too.

Each PF_XC_... and PF_XO_... below is one of these bits, or 0 if the flags do not enable the
feature.
*/
#if defined(__SSE3__)
#  define PF_XC_SSE3 PF_X86_SSE3
#else
#  define PF_XC_SSE3 0u
#endif

#if defined(__SSSE3__)
#  define PF_XC_SSSE3 PF_X86_SSSE3
#else
#  define PF_XC_SSSE3 0u
#endif

#if defined(__SSE4_1__)
#  define PF_XC_SSE41 PF_X86_SSE41
#else
#  define PF_XC_SSE41 0u
#endif

#if defined(__SSE4_2__)
#  define PF_XC_SSE42 PF_X86_SSE42
#else
#  define PF_XC_SSE42 0u
#endif

#if defined(__POPCNT__)
#  define PF_XC_POPCNT PF_X86_POPCNT
#else
#  define PF_XC_POPCNT 0u
#endif

#if defined(__GCC_HAVE_SYNC_COMPARE_AND_SWAP_16)
#  define PF_XC_CX16 PF_X86_CX16
#else
#  define PF_XC_CX16 0u
#endif

#if defined(__LAHF_SAHF__)
#  define PF_XC_LAHF PF_X86_LAHF
#else
#  define PF_XC_LAHF 0u
#endif

#if defined(__AVX__)
#  define PF_XC_AVX PF_X86_AVX
#else
#  define PF_XC_AVX 0u
#endif

#if defined(__FMA__)
#  define PF_XC_FMA PF_X86_FMA
#else
#  define PF_XC_FMA 0u
#endif

#if defined(__F16C__)
#  define PF_XC_F16C PF_X86_F16C
#else
#  define PF_XC_F16C 0u
#endif

#if defined(__MOVBE__)
#  define PF_XC_MOVBE PF_X86_MOVBE
#else
#  define PF_XC_MOVBE 0u
#endif

#if defined(__AVX2__)
#  define PF_XC_AVX2 PF_X86_AVX2
#else
#  define PF_XC_AVX2 0u
#endif

#if defined(__BMI__)
#  define PF_XC_BMI1 PF_X86_BMI1
#else
#  define PF_XC_BMI1 0u
#endif

#if defined(__BMI2__)
#  define PF_XC_BMI2 PF_X86_BMI2
#else
#  define PF_XC_BMI2 0u
#endif

#if defined(__LZCNT__)
#  define PF_XC_LZCNT PF_X86_LZCNT
#else
#  define PF_XC_LZCNT 0u
#endif

#if defined(__AVX512F__)
#  define PF_XC_AVX512F PF_X86_AVX512F
#else
#  define PF_XC_AVX512F 0u
#endif

#if defined(__AVX512DQ__)
#  define PF_XC_AVX512DQ PF_X86_AVX512DQ
#else
#  define PF_XC_AVX512DQ 0u
#endif

#if defined(__AVX512CD__)
#  define PF_XC_AVX512CD PF_X86_AVX512CD
#else
#  define PF_XC_AVX512CD 0u
#endif

#if defined(__AVX512BW__)
#  define PF_XC_AVX512BW PF_X86_AVX512BW
#else
#  define PF_XC_AVX512BW 0u
#endif

#if defined(__AVX512VL__)
#  define PF_XC_AVX512VL PF_X86_AVX512VL
#else
#  define PF_XC_AVX512VL 0u
#endif

#if defined(__AVX512VBMI2__)
#  define PF_XC_AVX512VBMI2 PF_X86_AVX512VBMI2
#else
#  define PF_XC_AVX512VBMI2 0u
#endif

#define PF_X86_COMPILED (PF_XC_SSE3 | PF_XC_SSSE3 | PF_XC_SSE41 | PF_XC_SSE42 | \
    PF_XC_POPCNT | PF_XC_CX16 | PF_XC_LAHF | PF_XC_AVX | PF_XC_FMA | PF_XC_F16C | PF_XC_MOVBE | \
    PF_XC_AVX2 | PF_XC_BMI1 | PF_XC_BMI2 | PF_XC_LZCNT | PF_XC_AVX512F | PF_XC_AVX512DQ | \
    PF_XC_AVX512CD | PF_XC_AVX512BW | PF_XC_AVX512VL | PF_XC_AVX512VBMI2)

#if defined(__AVX512FP16__)
#  define PF_XO_AVX512FP16 (1u << 0)
#else
#  define PF_XO_AVX512FP16 0u
#endif

#if defined(__AVX512BF16__)
#  define PF_XO_AVX512BF16 (1u << 1)
#else
#  define PF_XO_AVX512BF16 0u
#endif

#if defined(__AVX512VNNI__)
#  define PF_XO_AVX512VNNI (1u << 2)
#else
#  define PF_XO_AVX512VNNI 0u
#endif

#if defined(__AVX512VBMI__)
#  define PF_XO_AVX512VBMI (1u << 3)
#else
#  define PF_XO_AVX512VBMI 0u
#endif

#if defined(__AVX512BITALG__)
#  define PF_XO_AVX512BITALG (1u << 5)
#else
#  define PF_XO_AVX512BITALG 0u
#endif

#if defined(__AVX512VPOPCNTDQ__)
#  define PF_XO_AVX512VPOPCNTDQ (1u << 6)
#else
#  define PF_XO_AVX512VPOPCNTDQ 0u
#endif

#if defined(__AVX512IFMA__)
#  define PF_XO_AVX512IFMA (1u << 7)
#else
#  define PF_XO_AVX512IFMA 0u
#endif

#if defined(__AVX512ER__)
#  define PF_XO_AVX512ER (1u << 8)
#else
#  define PF_XO_AVX512ER 0u
#endif

#if defined(__AVX512PF__)
#  define PF_XO_AVX512PF (1u << 9)
#else
#  define PF_XO_AVX512PF 0u
#endif

#if defined(__AVX512VP2INTERSECT__)
#  define PF_XO_AVX512VP2INTERSECT (1u << 10)
#else
#  define PF_XO_AVX512VP2INTERSECT 0u
#endif

#if defined(__AVX10_1__)
#  define PF_XO_AVX10_1 (1u << 11)
#else
#  define PF_XO_AVX10_1 0u
#endif

#if defined(__AVX10_2__)
#  define PF_XO_AVX10_2 (1u << 12)
#else
#  define PF_XO_AVX10_2 0u
#endif

#if defined(__AVXVNNI__)
#  define PF_XO_AVXVNNI (1u << 13)
#else
#  define PF_XO_AVXVNNI 0u
#endif

#if defined(__AVXIFMA__)
#  define PF_XO_AVXIFMA (1u << 14)
#else
#  define PF_XO_AVXIFMA 0u
#endif

#if defined(__AVXVNNIINT8__)
#  define PF_XO_AVXVNNIINT8 (1u << 15)
#else
#  define PF_XO_AVXVNNIINT8 0u
#endif

#if defined(__AVXVNNIINT16__)
#  define PF_XO_AVXVNNIINT16 (1u << 16)
#else
#  define PF_XO_AVXVNNIINT16 0u
#endif

#if defined(__AVXNECONVERT__)
#  define PF_XO_AVXNECONVERT (1u << 17)
#else
#  define PF_XO_AVXNECONVERT 0u
#endif

#if defined(__FMA4__)
#  define PF_XO_FMA4 (1u << 18)
#else
#  define PF_XO_FMA4 0u
#endif

#if defined(__XOP__)
#  define PF_XO_XOP (1u << 19)
#else
#  define PF_XO_XOP 0u
#endif

#if defined(__TBM__)
#  define PF_XO_TBM (1u << 20)
#else
#  define PF_XO_TBM 0u
#endif

#if defined(__SSE4A__)
#  define PF_XO_SSE4A (1u << 21)
#else
#  define PF_XO_SSE4A 0u
#endif

#if defined(__GFNI__)
#  define PF_XO_GFNI (1u << 22)
#else
#  define PF_XO_GFNI 0u
#endif

#if defined(__VAES__)
#  define PF_XO_VAES (1u << 23)
#else
#  define PF_XO_VAES 0u
#endif

#if defined(__VPCLMULQDQ__)
#  define PF_XO_VPCLMULQDQ (1u << 24)
#else
#  define PF_XO_VPCLMULQDQ 0u
#endif

#if defined(__PRFCHW__)
#  define PF_XO_PRFCHW (1u << 25)
#else
#  define PF_XO_PRFCHW 0u
#endif

#if defined(__APX_F__)
#  define PF_XO_APX_F (1u << 26)
#else
#  define PF_XO_APX_F 0u
#endif

#define PF_X86_COMPILED_OTHER (PF_XO_AVX512FP16 | PF_XO_AVX512BF16 | PF_XO_AVX512VNNI | \
    PF_XO_AVX512VBMI | PF_XO_AVX512BITALG | PF_XO_AVX512VPOPCNTDQ | \
    PF_XO_AVX512IFMA | PF_XO_AVX512ER | PF_XO_AVX512PF | PF_XO_AVX512VP2INTERSECT | PF_XO_AVX10_1 | \
    PF_XO_AVX10_2 | PF_XO_AVXVNNI | PF_XO_AVXIFMA | PF_XO_AVXVNNIINT8 | PF_XO_AVXVNNIINT16 | \
    PF_XO_AVXNECONVERT | PF_XO_FMA4 | PF_XO_XOP | PF_XO_TBM | PF_XO_SSE4A | PF_XO_GFNI | \
    PF_XO_VAES | PF_XO_VPCLMULQDQ | PF_XO_PRFCHW | PF_XO_APX_F)

#if defined(PF_X86_CPUID)
/** Bit n of the register r. */
#define PF_CPUID_BIT(r, n) (((r) >> (n)) & 1u)

/**
Detects the features of the CPU.
@returns  the PF_X86_... bits of the features that a program can use

Each call asks again. The library stores the result, see cpu_get() in src/pffft_common.c.
*/
static unsigned pf_x86_features(void) {
  unsigned r[4], max, ext, c1, f = 0;
  int ymm = 0, zmm = 0;
  pf_cpuid(0, 0, r);
  max = r[0];
  if (max < 1) return 0;
  pf_cpuid(1, 0, r);
  c1 = r[2];
  if (PF_CPUID_BIT(c1, 0)) f |= PF_X86_SSE3;
  if (PF_CPUID_BIT(c1, 9)) f |= PF_X86_SSSE3;
  if (PF_CPUID_BIT(c1, 13)) f |= PF_X86_CX16;
  if (PF_CPUID_BIT(c1, 19)) f |= PF_X86_SSE41;
  if (PF_CPUID_BIT(c1, 20)) f |= PF_X86_SSE42;
  if (PF_CPUID_BIT(c1, 22)) f |= PF_X86_MOVBE;
  if (PF_CPUID_BIT(c1, 23)) f |= PF_X86_POPCNT;
  /* xgetbv faults if the system has not set OSXSAVE (bit 27). Bit 28 is AVX. */
  if (PF_CPUID_BIT(c1, 27) && PF_CPUID_BIT(c1, 28)) {
    unsigned long long xcr0 = pf_xgetbv0();
    ymm = (xcr0 & 6) == 6;
#  if defined(__APPLE__) /* macOS sets the bits for AVX-512 later, see the top of this file */
    zmm = ymm;
#  else
    zmm = (xcr0 & 0xe6) == 0xe6;
#  endif
  }
  if (ymm) {
    f |= PF_X86_AVX;
    if (PF_CPUID_BIT(c1, 12)) f |= PF_X86_FMA;
    if (PF_CPUID_BIT(c1, 29)) f |= PF_X86_F16C;
  }
  if (max >= 7) { /* above the highest leaf, Intel CPUs return the data of that leaf */
    pf_cpuid(7, 0, r);
    if (PF_CPUID_BIT(r[1], 3)) f |= PF_X86_BMI1;
    if (PF_CPUID_BIT(r[1], 8)) f |= PF_X86_BMI2;
    if (ymm && PF_CPUID_BIT(r[1], 5)) f |= PF_X86_AVX2;
    if (zmm && PF_CPUID_BIT(r[1], 16)) f |= PF_X86_AVX512F;
    if (zmm && PF_CPUID_BIT(r[1], 17)) f |= PF_X86_AVX512DQ;
    if (zmm && PF_CPUID_BIT(r[1], 28)) f |= PF_X86_AVX512CD;
    if (zmm && PF_CPUID_BIT(r[1], 30)) f |= PF_X86_AVX512BW;
    if (zmm && PF_CPUID_BIT(r[1], 31)) f |= PF_X86_AVX512VL;
    if (zmm && PF_CPUID_BIT(r[2], 6)) f |= PF_X86_AVX512VBMI2;
  }
  pf_cpuid(0x80000000u, 0, r);
  ext = r[0];
  if (ext >= 0x80000001u && ext <= 0x8000FFFFu) {
    pf_cpuid(0x80000001u, 0, r);
    if (PF_CPUID_BIT(r[2], 0)) f |= PF_X86_LAHF;
    if (PF_CPUID_BIT(r[2], 5)) f |= PF_X86_LZCNT;
  }
  return f;
}
#undef PF_CPUID_BIT
#endif

#endif /* PF_CPU_FEATURES_X86_H */
