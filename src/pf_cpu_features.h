/* Internal: the instruction sets that the CPU and the operating system
   give a program, for choosing among the SIMD variants built in. Static
   functions and macros only, valid C99 and C++, so that other sources of
   the project (tests/test_cpu_features.c) can include it too.

   x86: pf_x86_features() returns PF_X86_* bits. A bit means the program
   may use the instructions: the AVX-family bits (AVX, AVX2, FMA, F16C) are
   set only if the OS saves the YMM registers (OSXSAVE, then XCR0 bits 1
   and 2), the AVX-512 bits only if it saves the ZMM and mask registers too
   (XCR0 bits 5 to 7; on macOS, which turns that state on for a thread when
   it first uses AVX-512, as soon as it saves the YMM registers, as LLVM's
   compiler-rt does). Virtual machines and emulators report FMA or F16C without AVX
   (Docker on Apple Silicon does), and a missing BMI1 or LZCNT does not
   even fault: tzcnt and lzcnt then run as bsf and bsr and give other
   results. So a level is usable only if every bit of its set is there.

   32-bit Arm: pf_arm_features() returns PF_ARM_* bits, from the kernel's
   AT_HWCAP (Linux and Android 4.3 and later through getauxval(), FreeBSD
   12 and later through elf_aux_info()); 0 elsewhere.

   64-bit RISC-V: pf_rv_features() returns PF_RV_* bits, from the Linux
   kernel's riscv_hwprobe system call (Linux 6.4 and later; 0 before, and
   the kernel lets programs use V from 6.5 on). V needs AT_HWCAP's V too:
   riscv_hwprobe reports V 1.0 whether or not this process may use it,
   while the kernel clears AT_HWCAP's V for a process that may not (its
   per-process control, prctl(PR_RISCV_V_SET_CONTROL), and its default,
   sysctl abi.riscv_v_default_allow); a vector instruction there faults.
   AT_HWCAP alone does not do: boards with T-Head cores set its V bit for
   their vector extension 0.7.1, whose instructions are not RVV 1.0's;
   riscv_hwprobe reports V only for 1.0.

   Any: pf_cpu_features() is the detection of the architecture built
   (defined where there is one, as PF_CPU_DETECTS), PF_CPU_COMPILED and
   PF_CPU_COMPILED_OTHER (below) its features that the compiler's flags
   enable. */

#ifndef PF_CPU_FEATURES_H
#define PF_CPU_FEATURES_H

/* not ARM64EC, which defines _M_X64 too, and whose cpuid would describe the
   emulated x86 CPU; nor where the includer needs only the bits below
   (PF_CPU_FEATURES_NO_DETECT) */
#if (defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86)) && !defined(_M_ARM64EC) && \
    !defined(PF_CPU_FEATURES_NO_DETECT)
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

/* 32-bit Arm (not AArch64): the hardware capabilities that the kernel
   passes. Only where the includer asks for it (PF_CPU_FEATURES_ARM_DETECT):
   the call imports a function of the C library, and a new import in an
   ELF shared library moves all of its code. */
#if defined(__arm__) && !defined(__aarch64__) && defined(PF_CPU_FEATURES_ARM_DETECT) && \
    !defined(PF_CPU_FEATURES_NO_DETECT)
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

/* 64-bit RISC-V on Linux (and Android): riscv_hwprobe, system call 258,
   issued directly (the C library's wrapper is recent), and getauxval() for
   AT_HWCAP's V; only where the includer asks for it,
   PF_CPU_FEATURES_RISCV_DETECT, as on 32-bit Arm. riscv_hwprobe fills in
   the value of each key it knows and sets the others' keys to -1; a kernel
   before 6.4 returns -ENOSYS. */
#if defined(__riscv) && defined(__riscv_xlen) && __riscv_xlen == 64 && defined(__linux__) && \
    (defined(__GNUC__) || defined(__clang__)) && defined(PF_CPU_FEATURES_RISCV_DETECT) && \
    !defined(PF_CPU_FEATURES_NO_DETECT)
#  define PF_RV_HWPROBE 1
#  include <sys/auxv.h>
/* the kernel's struct riscv_hwprobe: two 64-bit fields, long on LP64 */
typedef struct pf_rv_hwprobe_pair { long key; unsigned long value; } pf_rv_hwprobe_pair;
static long pf_rv_hwprobe(pf_rv_hwprobe_pair *pairs, unsigned long count) {
  /* riscv_hwprobe(pairs, count, cpusetsize 0, cpus NULL: every CPU, flags 0) */
  register long a0 __asm__("a0") = (long)pairs;
  register long a1 __asm__("a1") = (long)count;
  register long a2 __asm__("a2") = 0;
  register long a3 __asm__("a3") = 0;
  register long a4 __asm__("a4") = 0;
  register long a7 __asm__("a7") = 258;
  __asm__ __volatile__("ecall" : "+r"(a0) : "r"(a1), "r"(a2), "r"(a3), "r"(a4), "r"(a7) : "memory");
  return a0;
}
#endif

/* x86 feature bits. Positions from Intel's SDM, vol. 2A, CPUID (the same as
   cpuid.h's bit_* macros). A set of features joins them with |, as a SIMD
   variant's requirements do (src/variants/<arch>.cmake). */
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

/* 32-bit Arm feature bits (AArch64 has NEON always). A set of features
   joins them with |, as a SIMD variant's requirements do
   (src/variants/armv7.cmake). The positions in AT_HWCAP are the Linux
   kernel's (arch/arm/include/uapi/asm/hwcap.h; FreeBSD uses the same). */
#define PF_ARM_V7    (1u << 0) /* ARMv7-A or later: implied by VFPv3 (HWCAP bit 13) or NEON */
#define PF_ARM_NEON  (1u << 1) /* HWCAP bit 12, Advanced SIMD (with 32 double registers) */
#define PF_ARM_VFPV4 (1u << 2) /* HWCAP bit 16: fused multiply-add, half-precision conversion */

/* 64-bit RISC-V feature bits beyond the base integer set (RV64I). A set
   of features joins them with |, as a SIMD variant's requirements do
   (src/variants/rv64.cmake). riscv_hwprobe reports M and A together (the
   base behaviour IMA), F and D together. */
#define PF_RV_M (1u << 0) /* integer multiplication and division */
#define PF_RV_A (1u << 1) /* atomics */
#define PF_RV_F (1u << 2) /* single-precision floating point */
#define PF_RV_D (1u << 3) /* double-precision floating point */
#define PF_RV_C (1u << 4) /* compressed instructions */
#define PF_RV_V (1u << 5) /* the vector extension, version 1.0 (VLEN 128 or more) */
/* RV64GC, what Linux distributions build for: -march=rv64gc (G is IMAFD,
   Zicsr and Zifencei; Linux's programs have the latter two always) */
#define PF_RV_GC (PF_RV_M | PF_RV_A | PF_RV_F | PF_RV_D | PF_RV_C)

/* the x86-64 psABI levels: what -march=x86-64-v2, -v3 and -v4 let the
   compiler use (x86-64-v1, SSE2, comes with x86-64 and is not checked) */
#define PF_X86_V2 (PF_X86_SSE3 | PF_X86_SSSE3 | PF_X86_SSE41 | PF_X86_SSE42 | PF_X86_POPCNT | \
                   PF_X86_CX16 | PF_X86_LAHF)
#define PF_X86_V3 (PF_X86_V2 | PF_X86_AVX | PF_X86_AVX2 | PF_X86_FMA | PF_X86_BMI1 | PF_X86_BMI2 | \
                   PF_X86_F16C | PF_X86_LZCNT | PF_X86_MOVBE)
#define PF_X86_V4 (PF_X86_V3 | PF_X86_AVX512F | PF_X86_AVX512DQ | PF_X86_AVX512CD | PF_X86_AVX512BW | \
                   PF_X86_AVX512VL)

/* The x86 features that the compiler's flags let it use in this translation
   unit, from its predefined macros: PF_X86_COMPILED, as PF_X86_* bits, and
   PF_X86_COMPILED_OTHER, the features that compilers use on their own and
   that pffft does not detect, one bit each. Both are constant expressions
   that #if takes too. A SIMD variant of a build that dispatches at run time
   checks its own against what it requires, and records them
   (pffft_dispatch_variant.h): it runs only where they exceed neither its
   requirements nor the baseline's. cl (not clang-cl) announces AVX, AVX2 and
   AVX-512 only: /arch:AVX lets it use SSE4.2 and POPCNT too, /arch:AVX2 the
   rest of x86-64-v3, /arch:AVX512 x86-64-v4. */
#if defined(_MSC_VER) && !defined(__clang__) && defined(__AVX512F__)
#  define PF_XC_CL PF_X86_V4
#elif defined(_MSC_VER) && !defined(__clang__) && defined(__AVX2__)
#  define PF_XC_CL PF_X86_V3
#elif defined(_MSC_VER) && !defined(__clang__) && defined(__AVX__)
#  define PF_XC_CL (PF_X86_V2 | PF_X86_AVX)
#else
#  define PF_XC_CL 0u
#endif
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
#define PF_X86_COMPILED (PF_XC_CL | PF_XC_SSE3 | PF_XC_SSSE3 | PF_XC_SSE41 | PF_XC_SSE42 | \
    PF_XC_POPCNT | PF_XC_CX16 | PF_XC_LAHF | PF_XC_AVX | PF_XC_FMA | PF_XC_F16C | PF_XC_MOVBE | \
    PF_XC_AVX2 | PF_XC_BMI1 | PF_XC_BMI2 | PF_XC_LZCNT | PF_XC_AVX512F | PF_XC_AVX512DQ | \
    PF_XC_AVX512CD | PF_XC_AVX512BW | PF_XC_AVX512VL)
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
#if defined(__AVX512VBMI2__)
#  define PF_XO_AVX512VBMI2 (1u << 4)
#else
#  define PF_XO_AVX512VBMI2 0u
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
#if defined(__AVX10_1__) || defined(__AVX10_VER__) /* cl's /arch:AVX10.x defines the latter only */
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
    PF_XO_AVX512VBMI | PF_XO_AVX512VBMI2 | PF_XO_AVX512BITALG | PF_XO_AVX512VPOPCNTDQ | \
    PF_XO_AVX512IFMA | PF_XO_AVX512ER | PF_XO_AVX512PF | PF_XO_AVX512VP2INTERSECT | PF_XO_AVX10_1 | \
    PF_XO_AVX10_2 | PF_XO_AVXVNNI | PF_XO_AVXIFMA | PF_XO_AVXVNNIINT8 | PF_XO_AVXVNNIINT16 | \
    PF_XO_AVXNECONVERT | PF_XO_FMA4 | PF_XO_XOP | PF_XO_TBM | PF_XO_SSE4A | PF_XO_GFNI | \
    PF_XO_VAES | PF_XO_VPCLMULQDQ | PF_XO_PRFCHW | PF_XO_APX_F)

/* The 32-bit Arm features that the compiler's flags let it use, as
   PF_X86_COMPILED and PF_X86_COMPILED_OTHER do for x86: PF_ARM_COMPILED,
   as PF_ARM_* bits, and PF_ARM_COMPILED_OTHER, those that pffft does not
   detect, one bit each: ARMv8 (AArch32), CRC32, the crypto instructions,
   hardware division (ARMv7VE, -mcpu=cortex-a7 or -a15), and half-precision
   conversion without VFPv4 (-mfpu=neon-fp16). */
#if defined(__arm__) && !defined(__aarch64__)
#  if defined(__ARM_ARCH) && __ARM_ARCH >= 7 && (!defined(__ARM_ARCH_PROFILE) || __ARM_ARCH_PROFILE == 'A')
#    define PF_AC_V7 PF_ARM_V7
#  else
#    define PF_AC_V7 0u
#  endif
#  if defined(__ARM_NEON)
#    define PF_AC_NEON PF_ARM_NEON
#  else
#    define PF_AC_NEON 0u
#  endif
#  if defined(__ARM_FEATURE_FMA)
#    define PF_AC_VFPV4 PF_ARM_VFPV4
#  else
#    define PF_AC_VFPV4 0u
#  endif
#  define PF_ARM_COMPILED (PF_AC_V7 | PF_AC_NEON | PF_AC_VFPV4)
#  if defined(__ARM_ARCH) && __ARM_ARCH >= 8
#    define PF_AO_V8 (1u << 0)
#  else
#    define PF_AO_V8 0u
#  endif
#  if defined(__ARM_FEATURE_CRC32)
#    define PF_AO_CRC32 (1u << 1)
#  else
#    define PF_AO_CRC32 0u
#  endif
#  if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES) || defined(__ARM_FEATURE_SHA2)
#    define PF_AO_CRYPTO (1u << 2)
#  else
#    define PF_AO_CRYPTO 0u
#  endif
#  if defined(__ARM_FEATURE_IDIV)
#    define PF_AO_IDIV (1u << 3)
#  else
#    define PF_AO_IDIV 0u
#  endif
#  if defined(__ARM_FP) && (__ARM_FP & 2) && !defined(__ARM_FEATURE_FMA)
#    define PF_AO_FP16 (1u << 4)
#  else
#    define PF_AO_FP16 0u
#  endif
#  define PF_ARM_COMPILED_OTHER (PF_AO_V8 | PF_AO_CRC32 | PF_AO_CRYPTO | PF_AO_IDIV | PF_AO_FP16)
#else
#  define PF_ARM_COMPILED 0u
#  define PF_ARM_COMPILED_OTHER 0u
#endif

/* The 64-bit RISC-V features that the compiler's flags let it use, as for
   x86: PF_RV_COMPILED, as PF_RV_* bits, and PF_RV_COMPILED_OTHER, those
   that pffft does not detect, one bit per group: a minimum vector length
   above V's 128 bits (zvl256b ...: code that assumes it fails where VLEN is
   128), vector code without V (Zve*), and extensions that add instructions
   compilers use on their own (bit manipulation, half-precision and
   additional floating point, conditional operations, more compressed
   instructions, cache-block operations, more atomics, cryptography, vector
   bit manipulation and cryptography, vector half precision, T-Head's
   vendor extensions). Hints (Zicbop, Zihintpause, Zihintntl) are left out:
   a CPU without them runs them as no-ops. */
#if defined(__riscv) && defined(__riscv_xlen) && __riscv_xlen == 64
#  if defined(__riscv_mul)
#    define PF_RC_M PF_RV_M
#  else
#    define PF_RC_M 0u
#  endif
#  if defined(__riscv_atomic)
#    define PF_RC_A PF_RV_A
#  else
#    define PF_RC_A 0u
#  endif
#  if defined(__riscv_flen) && __riscv_flen >= 32
#    define PF_RC_F PF_RV_F
#  else
#    define PF_RC_F 0u
#  endif
#  if defined(__riscv_flen) && __riscv_flen >= 64
#    define PF_RC_D PF_RV_D
#  else
#    define PF_RC_D 0u
#  endif
#  if defined(__riscv_compressed)
#    define PF_RC_C PF_RV_C
#  else
#    define PF_RC_C 0u
#  endif
#  if defined(__riscv_v)
#    define PF_RC_V PF_RV_V
#  else
#    define PF_RC_V 0u
#  endif
#  define PF_RV_COMPILED (PF_RC_M | PF_RC_A | PF_RC_F | PF_RC_D | PF_RC_C | PF_RC_V)
#  if defined(__riscv_v_min_vlen) && __riscv_v_min_vlen > 128
#    define PF_RO_ZVL (1u << 0)
#  else
#    define PF_RO_ZVL 0u
#  endif
#  if defined(__riscv_vector) && !defined(__riscv_v)
#    define PF_RO_ZVE (1u << 1)
#  else
#    define PF_RO_ZVE 0u
#  endif
#  if defined(__riscv_zba) || defined(__riscv_zbb) || defined(__riscv_zbc) || defined(__riscv_zbs) || \
      defined(__riscv_zbkb) || defined(__riscv_zbkc) || defined(__riscv_zbkx)
#    define PF_RO_B (1u << 2)
#  else
#    define PF_RO_B 0u
#  endif
#  if defined(__riscv_zfh) || defined(__riscv_zfhmin) || defined(__riscv_zfa) || defined(__riscv_zfbfmin)
#    define PF_RO_ZF (1u << 3)
#  else
#    define PF_RO_ZF 0u
#  endif
#  if defined(__riscv_zicond) || defined(__riscv_xventanacondops)
#    define PF_RO_ZICOND (1u << 4)
#  else
#    define PF_RO_ZICOND 0u
#  endif
#  if defined(__riscv_zcb) || defined(__riscv_zcmop) || defined(__riscv_zcmp) || defined(__riscv_zcmt) || \
      defined(__riscv_zimop)
#    define PF_RO_ZC (1u << 5)
#  else
#    define PF_RO_ZC 0u
#  endif
#  if defined(__riscv_zicbom) || defined(__riscv_zicboz)
#    define PF_RO_ZICBO (1u << 6)
#  else
#    define PF_RO_ZICBO 0u
#  endif
#  if defined(__riscv_zacas) || defined(__riscv_zabha) || defined(__riscv_zawrs)
#    define PF_RO_ZA (1u << 7)
#  else
#    define PF_RO_ZA 0u
#  endif
#  if defined(__riscv_zknd) || defined(__riscv_zkne) || defined(__riscv_zknh) || defined(__riscv_zksed) || \
      defined(__riscv_zksh)
#    define PF_RO_ZK (1u << 8)
#  else
#    define PF_RO_ZK 0u
#  endif
#  if defined(__riscv_zvbb) || defined(__riscv_zvbc) || defined(__riscv_zvkb) || defined(__riscv_zvkg) || \
      defined(__riscv_zvkned) || defined(__riscv_zvknha) || defined(__riscv_zvknhb) || defined(__riscv_zvksed) || \
      defined(__riscv_zvksh)
#    define PF_RO_ZVK (1u << 9)
#  else
#    define PF_RO_ZVK 0u
#  endif
#  if defined(__riscv_zvfh) || defined(__riscv_zvfhmin) || defined(__riscv_zvfbfmin) || defined(__riscv_zvfbfwma)
#    define PF_RO_ZVF (1u << 10)
#  else
#    define PF_RO_ZVF 0u
#  endif
#  if defined(__riscv_xtheadvector) || defined(__riscv_xtheadba) || defined(__riscv_xtheadbb) || \
      defined(__riscv_xtheadbs) || defined(__riscv_xtheadcondmov) || defined(__riscv_xtheadfmemidx) || \
      defined(__riscv_xtheadmac) || defined(__riscv_xtheadmemidx) || defined(__riscv_xtheadmempair)
#    define PF_RO_XTHEAD (1u << 11)
#  else
#    define PF_RO_XTHEAD 0u
#  endif
#  define PF_RV_COMPILED_OTHER (PF_RO_ZVL | PF_RO_ZVE | PF_RO_B | PF_RO_ZF | PF_RO_ZICOND | PF_RO_ZC | \
    PF_RO_ZICBO | PF_RO_ZA | PF_RO_ZK | PF_RO_ZVK | PF_RO_ZVF | PF_RO_XTHEAD)
#else
#  define PF_RV_COMPILED 0u
#  define PF_RV_COMPILED_OTHER 0u
#endif

/* those of the architecture built */
#if defined(__arm__) && !defined(__aarch64__)
#  define PF_CPU_COMPILED PF_ARM_COMPILED
#  define PF_CPU_COMPILED_OTHER PF_ARM_COMPILED_OTHER
#elif defined(__riscv) && defined(__riscv_xlen) && __riscv_xlen == 64
#  define PF_CPU_COMPILED PF_RV_COMPILED
#  define PF_CPU_COMPILED_OTHER PF_RV_COMPILED_OTHER
#else
#  define PF_CPU_COMPILED PF_X86_COMPILED
#  define PF_CPU_COMPILED_OTHER PF_X86_COMPILED_OTHER
#endif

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

#if defined(PF_RV_HWPROBE)
static unsigned pf_rv_features(void) {
  /* keys 3 (base behaviour: bit 0, IMA) and 4 (IMA_EXT_0: bit 0 F and D,
     bit 1 C, bit 2 V) */
  pf_rv_hwprobe_pair p[2];
  unsigned f = 0;
  p[0].key = 3;
  p[0].value = 0;
  p[1].key = 4;
  p[1].value = 0;
  if (pf_rv_hwprobe(p, 2) != 0) return 0;
  if (p[0].key == 3 && (p[0].value & 1u)) f |= PF_RV_M | PF_RV_A;
  if (p[1].key == 4) {
    if (p[1].value & 1u) f |= PF_RV_F | PF_RV_D;
    if (p[1].value & 2u) f |= PF_RV_C;
    if (p[1].value & 4u) f |= PF_RV_V;
  }
  /* V that this process may use (above) */
  if ((f & PF_RV_V) && !(getauxval(AT_HWCAP) & (1ul << ('V' - 'A')))) f &= ~PF_RV_V;
  return f;
}
#endif

/* the detection of the architecture built, where there is one */
#if defined(PF_X86_CPUID)
#  define PF_CPU_DETECTS 1
#  define pf_cpu_features() pf_x86_features()
#elif defined(PF_ARM_HWCAP)
#  define PF_CPU_DETECTS 1
#  define pf_cpu_features() pf_arm_features()
#elif defined(PF_RV_HWPROBE)
#  define PF_CPU_DETECTS 1
#  define pf_cpu_features() pf_rv_features()
#endif

#endif /* PF_CPU_FEATURES_H */
