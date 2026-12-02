/* The features that pffft detects to choose a SIMD variant
   (src/pf_cpu_features.h). x86: consistent among themselves and, where the
   compiler can say it, the same features as its own __builtin_cpu_supports().
   32-bit Arm: the same as the kernel's list in /proc/cpuinfo (a 32-bit
   Linux kernel).
   Prints what it found. Elsewhere there is nothing to check. */
#define PF_CPU_FEATURES_ARM_DETECT
#include "pf_cpu_features.h"

#include <stdio.h>
#include <string.h>

#if defined(PF_X86_CPUID)
static const struct { unsigned bit; const char *name; } names[] = {
  {PF_X86_SSE3, "sse3"}, {PF_X86_SSSE3, "ssse3"}, {PF_X86_SSE41, "sse4.1"}, {PF_X86_SSE42, "sse4.2"},
  {PF_X86_POPCNT, "popcnt"}, {PF_X86_CX16, "cx16"}, {PF_X86_LAHF, "lahf"}, {PF_X86_AVX, "avx"},
  {PF_X86_FMA, "fma"}, {PF_X86_F16C, "f16c"}, {PF_X86_MOVBE, "movbe"}, {PF_X86_AVX2, "avx2"},
  {PF_X86_BMI1, "bmi1"}, {PF_X86_BMI2, "bmi2"}, {PF_X86_LZCNT, "lzcnt"}, {PF_X86_AVX512F, "avx512f"},
  {PF_X86_AVX512DQ, "avx512dq"}, {PF_X86_AVX512CD, "avx512cd"}, {PF_X86_AVX512BW, "avx512bw"},
  {PF_X86_AVX512VL, "avx512vl"},
};

/* the compilers whose __builtin_cpu_supports() knows these feature names
   (not clang-cl: its runtime library, which defines the CPU model, is not
   linked). Not the psABI levels "x86-64-v2"/"-v3"/"-v4": clang 16 and 17
   reject them, and libgcc before GCC 12 never sets them. The AVX-512 names
   from GCC 8 (and clang 6). Not on macOS, where compiler-rt and libgcc
   disagree on the AVX-512 state, which macOS turns on lazily (libgcc asks
   the kernel, compiler-rt and pffft trust cpuid). */
#if ((defined(__clang__) && __clang_major__ >= 6) || (!defined(__clang__) && defined(__GNUC__) && __GNUC__ >= 5)) && \
    !defined(_MSC_VER)
#  define HAVE_CPU_SUPPORTS 1
#  if (defined(__clang__) || __GNUC__ >= 8) && !defined(__APPLE__)
#    define HAVE_CPU_SUPPORTS_AVX512 1
#  endif
#endif

int main(void) {
  unsigned f = pf_x86_features(), i;
  int v2 = (f & PF_X86_V2) == PF_X86_V2, v3 = (f & PF_X86_V3) == PF_X86_V3, v4 = (f & PF_X86_V4) == PF_X86_V4;
  int failed = 0;
  printf("x86 features:");
  for (i = 0; i < sizeof names / sizeof names[0]; i++)
    if (f & names[i].bit) printf(" %s", names[i].name);
  printf("\nx86-64-v2: %s, x86-64-v3: %s, x86-64-v4: %s\n", v2 ? "yes" : "no", v3 ? "yes" : "no", v4 ? "yes" : "no");
  /* the AVX family only with usable AVX */
  if ((f & (PF_X86_FMA | PF_X86_F16C | PF_X86_AVX2)) && !(f & PF_X86_AVX)) {
    printf("FAILED: FMA, F16C or AVX2 without AVX\n");
    failed = 1;
  }
  if ((f & (PF_X86_AVX512F | PF_X86_AVX512DQ | PF_X86_AVX512CD | PF_X86_AVX512BW | PF_X86_AVX512VL)) &&
      !(f & PF_X86_AVX)) {
    printf("FAILED: AVX-512 without AVX\n");
    failed = 1;
  }
#if defined(HAVE_CPU_SUPPORTS)
  {
    /* bit by bit against the compiler's view, both ways; FMA and AVX2 only
       where it sees usable AVX (some runtimes report FMA without it) */
    int avx = __builtin_cpu_supports("avx") != 0;
    struct { unsigned bit; int has; const char *name; } cmp[] = {
      {PF_X86_SSE3, 0, "sse3"}, {PF_X86_SSSE3, 0, "ssse3"}, {PF_X86_SSE41, 0, "sse4.1"},
      {PF_X86_SSE42, 0, "sse4.2"}, {PF_X86_POPCNT, 0, "popcnt"}, {PF_X86_AVX, 0, "avx"},
      {PF_X86_FMA, 0, "fma"}, {PF_X86_AVX2, 0, "avx2"}, {PF_X86_BMI1, 0, "bmi"}, {PF_X86_BMI2, 0, "bmi2"},
    };
    cmp[0].has = __builtin_cpu_supports("sse3") != 0;
    cmp[1].has = __builtin_cpu_supports("ssse3") != 0;
    cmp[2].has = __builtin_cpu_supports("sse4.1") != 0;
    cmp[3].has = __builtin_cpu_supports("sse4.2") != 0;
    cmp[4].has = __builtin_cpu_supports("popcnt") != 0;
    cmp[5].has = avx;
    cmp[6].has = avx && __builtin_cpu_supports("fma") != 0;
    cmp[7].has = avx && __builtin_cpu_supports("avx2") != 0;
    cmp[8].has = __builtin_cpu_supports("bmi") != 0;
    cmp[9].has = __builtin_cpu_supports("bmi2") != 0;
    for (i = 0; i < sizeof cmp / sizeof cmp[0]; i++) {
      if (cmp[i].has != ((f & cmp[i].bit) != 0)) {
        printf("FAILED: %s: the compiler says %s, pffft %s\n", cmp[i].name, cmp[i].has ? "yes" : "no",
               (f & cmp[i].bit) ? "yes" : "no");
        failed = 1;
      }
    }
  }
#endif
#if defined(HAVE_CPU_SUPPORTS_AVX512)
  {
    struct { unsigned bit; int has; const char *name; } cmp[] = {
      {PF_X86_AVX512F, 0, "avx512f"}, {PF_X86_AVX512DQ, 0, "avx512dq"}, {PF_X86_AVX512CD, 0, "avx512cd"},
      {PF_X86_AVX512BW, 0, "avx512bw"}, {PF_X86_AVX512VL, 0, "avx512vl"},
    };
    cmp[0].has = __builtin_cpu_supports("avx512f") != 0;
    cmp[1].has = __builtin_cpu_supports("avx512dq") != 0;
    cmp[2].has = __builtin_cpu_supports("avx512cd") != 0;
    cmp[3].has = __builtin_cpu_supports("avx512bw") != 0;
    cmp[4].has = __builtin_cpu_supports("avx512vl") != 0;
    for (i = 0; i < sizeof cmp / sizeof cmp[0]; i++) {
      if (cmp[i].has != ((f & cmp[i].bit) != 0)) {
        printf("FAILED: %s: the compiler says %s, pffft %s\n", cmp[i].name, cmp[i].has ? "yes" : "no",
               (f & cmp[i].bit) ? "yes" : "no");
        failed = 1;
      }
    }
  }
#endif
  return failed;
}
#elif defined(PF_ARM_HWCAP)
int main(void) {
  static const struct { unsigned bit; const char *name; } names[] = {
    {PF_ARM_V7, "armv7"}, {PF_ARM_NEON, "neon"}, {PF_ARM_VFPV4, "vfpv4"},
  };
  unsigned f = pf_arm_features(), i;
  int failed = 0;
  char line[1024];
  FILE *in;
  printf("32-bit Arm: HWCAP %#lx:", pf_arm_hwcap());
  for (i = 0; i < sizeof names / sizeof names[0]; i++)
    if (f & names[i].bit) printf(" %s", names[i].name);
  printf("\n");
  if (f & ~(PF_ARM_V7 | PF_ARM_NEON | PF_ARM_VFPV4)) {
    printf("FAILED: unknown bits\n");
    failed = 1;
  }
  if ((f & PF_ARM_NEON) && !(f & PF_ARM_V7)) {
    printf("FAILED: NEON without ARMv7\n");
    failed = 1;
  }
  /* the kernel's names of the features, where it lists them */
  in = fopen("/proc/cpuinfo", "r");
  while (in && fgets(line, sizeof line, in)) {
    /* a 64-bit kernel lists AArch64's names (asimd) to a 32-bit program */
    if (!strncmp(line, "Features", 8) && strstr(line, " asimd")) {
      printf("%s(AArch64's names: not compared)\n", line);
      break;
    }
    if (!strncmp(line, "Features", 8)) {
      const char *words[2] = {"neon", "vfpv4"};
      const unsigned bits[2] = {PF_ARM_NEON, PF_ARM_VFPV4};
      printf("%s", line);
      for (i = 0; i < 2; i++) {
        char w[16];
        int has;
        snprintf(w, sizeof w, " %s", words[i]);
        has = strstr(line, w) && (strstr(line, w)[strlen(w)] == ' ' || strstr(line, w)[strlen(w)] == '\n' ||
                                  strstr(line, w)[strlen(w)] == 0);
        if (has != ((f & bits[i]) != 0)) {
          printf("FAILED: %s: /proc/cpuinfo says %s, pffft %s\n", words[i], has ? "yes" : "no",
                 (f & bits[i]) ? "yes" : "no");
          failed = 1;
        }
      }
      break;
    }
  }
  if (in) fclose(in);
  return failed;
}
#else
int main(void) {
  printf("not x86 or 32-bit Arm, or no detection there: nothing to check\n");
  return 0;
}
#endif
