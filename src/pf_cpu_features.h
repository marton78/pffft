/* Internal: the instruction sets that the CPU and the operating system
   give a program, for choosing among the SIMD variants built in. Static
   functions and macros only, valid C99 and C++, so that other sources of
   the project (the convolution benchmark's dispatcher) can include it too.

   x86: pf_x86_features() returns PF_X86_* bits. A bit means the program
   may use the instructions: the AVX-family bits (AVX, AVX2, FMA, F16C) are
   set only if the OS saves the YMM registers (OSXSAVE, then XCR0 bits 1
   and 2), the AVX-512 bits only if it saves the ZMM and mask registers too
   (XCR0 bits 5 to 7; on macOS, which turns that state on for a thread when
   it first uses AVX-512, as soon as it saves the YMM registers, as LLVM's
   compiler-rt does). Virtual machines and emulators report FMA or F16C without AVX
   (Docker on Apple Silicon does), and a missing BMI1 or LZCNT does not
   even fault: tzcnt and lzcnt then run as bsf and bsr and give other
   results. So a level is usable only if every bit of its set is there. */

#ifndef PF_CPU_FEATURES_H
#define PF_CPU_FEATURES_H

/* not ARM64EC, which defines _M_X64 too, and whose cpuid would describe the
   emulated x86 CPU */
#if (defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86)) && !defined(_M_ARM64EC)
#  if defined(_MSC_VER) /* cl and clang-cl */
#    include <intrin.h>
#    include <immintrin.h> /* _xgetbv */
#    define PF_X86_CPUID 1
static void pf_cpuid(unsigned leaf, unsigned sub, unsigned r[4]) {
  int v[4];
  __cpuidex(v, (int)leaf, (int)sub);
  r[0] = (unsigned)v[0]; r[1] = (unsigned)v[1]; r[2] = (unsigned)v[2]; r[3] = (unsigned)v[3];
}
static unsigned long long pf_xgetbv0(void) { return _xgetbv(0); }
#  elif defined(__GNUC__) || defined(__clang__)
#    include <cpuid.h>
#    define PF_X86_CPUID 1
static void pf_cpuid(unsigned leaf, unsigned sub, unsigned r[4]) {
  __cpuid_count(leaf, sub, r[0], r[1], r[2], r[3]);
}
/* xgetbv as its bytes (0f 01 d0): GCC's and Clang's _xgetbv needs -mxsave,
   which the baseline must not have, and old assemblers lack the mnemonic */
static unsigned long long pf_xgetbv0(void) {
  unsigned lo, hi;
  __asm__ __volatile__(".byte 0x0f, 0x01, 0xd0" : "=a"(lo), "=d"(hi) : "c"(0));
  return (unsigned long long)hi << 32 | lo;
}
#  endif /* another compiler: no detection, the baseline only */
#endif

/* x86 feature bits. Positions from Intel's SDM, vol. 2A, CPUID (the same as
   cpuid.h's bit_* macros). */
#define PF_X86_SSE3   (1u << 0)  /* leaf 1 ECX 0 */
#define PF_X86_SSSE3  (1u << 1)  /* leaf 1 ECX 9 */
#define PF_X86_SSE41  (1u << 2)  /* leaf 1 ECX 19 */
#define PF_X86_SSE42  (1u << 3)  /* leaf 1 ECX 20 */
#define PF_X86_POPCNT (1u << 4)  /* leaf 1 ECX 23 */
#define PF_X86_CX16   (1u << 5)  /* leaf 1 ECX 13, CMPXCHG16B */
#define PF_X86_LAHF   (1u << 6)  /* leaf 0x80000001 ECX 0, LAHF/SAHF in 64-bit mode */
#define PF_X86_AVX    (1u << 7)  /* leaf 1 ECX 28, with OSXSAVE (ECX 27) and XCR0 bits 1, 2 */
#define PF_X86_FMA    (1u << 8)  /* leaf 1 ECX 12, only with PF_X86_AVX */
#define PF_X86_F16C   (1u << 9)  /* leaf 1 ECX 29, only with PF_X86_AVX */
#define PF_X86_MOVBE  (1u << 10) /* leaf 1 ECX 22 */
#define PF_X86_AVX2   (1u << 11) /* leaf 7.0 EBX 5, only with PF_X86_AVX */
#define PF_X86_BMI1   (1u << 12) /* leaf 7.0 EBX 3 */
#define PF_X86_BMI2   (1u << 13) /* leaf 7.0 EBX 8 */
#define PF_X86_LZCNT  (1u << 14) /* leaf 0x80000001 ECX 5 (ABM) */
#define PF_X86_AVX512F  (1u << 15) /* leaf 7.0 EBX 16, only with the ZMM state */
#define PF_X86_AVX512DQ (1u << 16) /* leaf 7.0 EBX 17, ditto */
#define PF_X86_AVX512CD (1u << 17) /* leaf 7.0 EBX 28, ditto */
#define PF_X86_AVX512BW (1u << 18) /* leaf 7.0 EBX 30, ditto */
#define PF_X86_AVX512VL (1u << 19) /* leaf 7.0 EBX 31, ditto */

/* the x86-64 psABI levels: what -march=x86-64-v2, -v3 and -v4 let the
   compiler use (x86-64-v1, SSE2, comes with x86-64 and is not checked) */
#define PF_X86_V2 (PF_X86_SSE3 | PF_X86_SSSE3 | PF_X86_SSE41 | PF_X86_SSE42 | PF_X86_POPCNT | \
                   PF_X86_CX16 | PF_X86_LAHF)
#define PF_X86_V3 (PF_X86_V2 | PF_X86_AVX | PF_X86_AVX2 | PF_X86_FMA | PF_X86_BMI1 | PF_X86_BMI2 | \
                   PF_X86_F16C | PF_X86_LZCNT | PF_X86_MOVBE)
#define PF_X86_V4 (PF_X86_V3 | PF_X86_AVX512F | PF_X86_AVX512DQ | PF_X86_AVX512CD | PF_X86_AVX512BW | \
                   PF_X86_AVX512VL)

#if defined(PF_X86_CPUID)
#define PF_CPUID_BIT(r, n) (((r) >> (n)) & 1u)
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
  /* xgetbv faults unless the OS has set OSXSAVE */
  if (PF_CPUID_BIT(c1, 27) && PF_CPUID_BIT(c1, 28)) {
    unsigned long long xcr0 = pf_xgetbv0();
    ymm = (xcr0 & 6) == 6;
#  if defined(__APPLE__)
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
  if (max >= 7) { /* beyond the highest leaf, Intel answers with that leaf's data */
    pf_cpuid(7, 0, r);
    if (PF_CPUID_BIT(r[1], 3)) f |= PF_X86_BMI1;
    if (PF_CPUID_BIT(r[1], 8)) f |= PF_X86_BMI2;
    if (ymm && PF_CPUID_BIT(r[1], 5)) f |= PF_X86_AVX2;
    if (zmm && PF_CPUID_BIT(r[1], 16)) f |= PF_X86_AVX512F;
    if (zmm && PF_CPUID_BIT(r[1], 17)) f |= PF_X86_AVX512DQ;
    if (zmm && PF_CPUID_BIT(r[1], 28)) f |= PF_X86_AVX512CD;
    if (zmm && PF_CPUID_BIT(r[1], 30)) f |= PF_X86_AVX512BW;
    if (zmm && PF_CPUID_BIT(r[1], 31)) f |= PF_X86_AVX512VL;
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

#endif /* PF_CPU_FEATURES_H */
