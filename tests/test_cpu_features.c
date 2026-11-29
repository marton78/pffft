/* The x86 features that pffft detects to choose a SIMD variant
   (src/pf_cpu_features.h): consistent among themselves and, where the
   compiler can say it, the same features as its own __builtin_cpu_supports().
   Prints what it found. Elsewhere there is nothing to check. */
#include "pf_cpu_features.h"

#include <stdio.h>

#if defined(PF_X86_CPUID)
static const struct { unsigned bit; const char *name; } names[] = {
  {PF_X86_SSE3, "sse3"}, {PF_X86_SSSE3, "ssse3"}, {PF_X86_SSE41, "sse4.1"}, {PF_X86_SSE42, "sse4.2"},
  {PF_X86_POPCNT, "popcnt"}, {PF_X86_CX16, "cx16"}, {PF_X86_LAHF, "lahf"}, {PF_X86_AVX, "avx"},
  {PF_X86_FMA, "fma"}, {PF_X86_F16C, "f16c"}, {PF_X86_MOVBE, "movbe"}, {PF_X86_AVX2, "avx2"},
  {PF_X86_BMI1, "bmi1"}, {PF_X86_BMI2, "bmi2"}, {PF_X86_LZCNT, "lzcnt"},
};

/* the compilers whose __builtin_cpu_supports() knows these feature names
   (not clang-cl: its runtime library, which defines the CPU model, is not
   linked). Not the psABI levels "x86-64-v2"/"-v3": clang 16 and 17 reject
   them, and libgcc before GCC 12 never sets them. */
#if ((defined(__clang__) && __clang_major__ >= 6) || (!defined(__clang__) && defined(__GNUC__) && __GNUC__ >= 5)) && \
    !defined(_MSC_VER)
#  define HAVE_CPU_SUPPORTS 1
#endif

int main(void) {
  unsigned f = pf_x86_features(), i;
  int v2 = (f & PF_X86_V2) == PF_X86_V2, v3 = (f & PF_X86_V3) == PF_X86_V3, failed = 0;
  printf("x86 features:");
  for (i = 0; i < sizeof names / sizeof names[0]; i++)
    if (f & names[i].bit) printf(" %s", names[i].name);
  printf("\nx86-64-v2: %s, x86-64-v3: %s\n", v2 ? "yes" : "no", v3 ? "yes" : "no");
  /* the AVX family only with usable AVX */
  if ((f & (PF_X86_FMA | PF_X86_F16C | PF_X86_AVX2)) && !(f & PF_X86_AVX)) {
    printf("FAILED: FMA, F16C or AVX2 without AVX\n");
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
  return failed;
}
#else
int main(void) {
  printf("not x86, or a compiler without cpuid: nothing to check\n");
  return 0;
}
#endif
