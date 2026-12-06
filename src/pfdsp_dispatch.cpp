/* The SIMD variants of pfdsp (pfdsp.h, pfdsp_dispatch.h): in a build that
   dispatches at run time, "x86-64" and "x86-64-v3" (32-bit Arm: "scalar"
   and "NEON"), and the choice between them; in any other, one, the
   functions as it compiled them, named for the instruction set that it
   targets. */
#include "pfdsp.h"
#include "pfdsp_dispatch.h"

#include <stddef.h>

#ifdef PFDSP_DISPATCH

#define PF_CPU_FEATURES_ARM_DETECT /* 32-bit Arm: getauxval() */
#include "pf_cpu_features.h"

/* the variants built in, the baseline first; constant: initialised without
   code at load time */
static const struct pfdsp_variant pfdsp_variants[] = {
    {PFDSP_BASELINE_NAME, PFDSP_BASELINE_MIXER, PFDSP_BASELINE_CARRIER},
#  ifdef PFDSP_VARIANT_X86V3
    {"x86-64-v3", &pfdsp_x86_64_v3_mixer_table, &pfdsp_x86_64_v3_carrier_table},
#  endif
#  ifdef PFDSP_VARIANT_ARMV7NEON
    {"NEON", &pfdsp_neon_mixer_table, &pfdsp_neon_carrier_table},
#  endif
};
#define PFDSP_VARIANT_COUNT ((int)(sizeof(pfdsp_variants) / sizeof(pfdsp_variants[0])))

/* the CPU features that each variant needs (pf_cpu_features.h): those of
   the line x86_64_v3 of src/variants/x86_64.cmake (armv7_neon of
   src/variants/armv7.cmake); each variant needs those of the variants
   before it */
static const unsigned pfdsp_required[] = {
    0,
#  ifdef PFDSP_VARIANT_X86V3
    PFDSP_REQUIRES_X86V3,
#  endif
#  ifdef PFDSP_VARIANT_ARMV7NEON
    PFDSP_REQUIRES_ARMV7NEON,
#  endif
};

/* the CPU features that each variant's flags enable (PF_CPU_COMPILED,
   PF_CPU_COMPILED_OTHER), the baseline's those of this file */
static const unsigned pfdsp_baseline_compiled[2] = {PF_CPU_COMPILED, PF_CPU_COMPILED_OTHER};
static const unsigned *const pfdsp_compiled[] = {
    pfdsp_baseline_compiled,
#  ifdef PFDSP_VARIANT_X86V3
    pfdsp_x86_64_v3_compiled,
#  endif
#  ifdef PFDSP_VARIANT_ARMV7NEON
    pfdsp_neon_compiled,
#  endif
};

/* whether a CPU with the features runs variant i (0, 1, ...): it has what
   the variant needs, and the variant's flags enable nothing beyond that and
   the baseline's flags (a line of the table whose flags enable more than
   its requirements never runs, as in pffft) */
static int pfdsp_runs(int i, unsigned features) {
  return !(pfdsp_required[i] & ~features) &&
         !(pfdsp_compiled[i][0] & ~(pfdsp_required[i] | pfdsp_compiled[0][0])) &&
         !(pfdsp_compiled[i][1] & ~pfdsp_compiled[0][1]);
}

/* the best variant this CPU runs (1, 2, ...) */
static int pfdsp_detect(void) {
  unsigned features = 0;
  int k = PFDSP_VARIANT_COUNT;
#  if defined(PF_CPU_DETECTS)
  features = pf_cpu_features();
#  endif
  while (k > 1 && !pfdsp_runs(k - 1, features)) k--;
  return k;
}

/* The best variant, found once per process where atomics allow it: the
   number is all that threads share, so a thread that finds it first
   stores it, and one that finds it at the same time stores the same
   number. No C++ runtime: no function-local static, no std::atomic. */
#  if defined(__GNUC__) || defined(__clang__)
static int pfdsp_best_k; /* 0: not found yet */
static int pfdsp_best(void) {
  int k = __atomic_load_n(&pfdsp_best_k, __ATOMIC_ACQUIRE);
  if (!k) {
    k = pfdsp_detect();
    __atomic_store_n(&pfdsp_best_k, k, __ATOMIC_RELEASE);
  }
  return k;
}
#  elif defined(_MSC_VER)
#    include <intrin.h>
static volatile long pfdsp_best_k; /* 0: not found yet */
static int pfdsp_best(void) {
  long k = pfdsp_best_k; /* an aligned long is read whole: no lock on every call */
  if (!k) {
    k = pfdsp_detect();
    _InterlockedExchange(&pfdsp_best_k, k);
  }
  return (int)k;
}
#  else
static int pfdsp_best(void) { return pfdsp_detect(); }
#  endif

const struct pfdsp_variant *pfdsp_dispatch_variant(void) { return &pfdsp_variants[pfdsp_best() - 1]; }

/* a CPU that runs a variant runs those before it */
const struct pfdsp_variant *pfdsp_variant_table(int k) {
  return k >= 1 && k <= pfdsp_best() ? &pfdsp_variants[k - 1] : NULL;
}

const char *pfdsp_variant_name(int k) {
  return k >= 1 && k <= PFDSP_VARIANT_COUNT ? pfdsp_variants[k - 1].name : NULL;
}

const char *pfdsp_default_variant(void) { return pfdsp_variants[pfdsp_best() - 1].name; }

#else /* one variant */

#include "simd/pf_fma_x86.h" /* PFFFT_X86_HAVE_FMA */

/* x86-64-v3 has more than AVX2 and FMA (BMI1, BMI2, LZCNT, MOVBE, F16C),
   but those two are what the compiler can use in this code. MSVC (cl)
   defines no __FMA__: /arch:AVX2 includes FMA there (pf_fma_x86.h). ARM64EC
   defines _M_X64, but is Arm code. */
#if defined(PFFFT_SIMD_DISABLE)
#  define PFDSP_BUILD_NAME "scalar"
#elif !defined(_M_ARM64EC) && (defined(__x86_64__) || defined(_M_X64))
#  if defined(__AVX2__) && defined(PFFFT_X86_HAVE_FMA)
#    define PFDSP_BUILD_NAME "x86-64-v3"
#  else
#    define PFDSP_BUILD_NAME "x86-64"
#  endif
#elif defined(__i386__) || defined(_M_IX86)
#  define PFDSP_BUILD_NAME "x86"
/* the SIMD backends of the mixers (simd/pf_float.h), on the conditions of
   their headers. MSVC (cl) for ARM64EC defines neither __ARM_NEON nor
   _M_ARM64: the mixers take the four-lane scalar code there. */
#elif defined(__ARM_NEON) || defined(_M_ARM64)
#  define PFDSP_BUILD_NAME "NEON"
#elif (defined(__ppc__) || defined(__ppc64__) || defined(__powerpc__) || defined(__powerpc64__)) && \
    (defined(__VEC__) || defined(__ALTIVEC__))
#  define PFDSP_BUILD_NAME "AltiVec"
#elif defined(__riscv_vector)
#  define PFDSP_BUILD_NAME "RVV"
#elif defined(__wasm_simd128__)
#  define PFDSP_BUILD_NAME "WASM-SIMD"
#elif defined(PFFFT_ENABLE_HELIUM) && defined(__ARM_FEATURE_MVE) && (__ARM_FEATURE_MVE & 2)
#  define PFDSP_BUILD_NAME "Helium"
#else
#  define PFDSP_BUILD_NAME "scalar"
#endif

/* constant: initialised without code at load time */
static const struct pfdsp_variant pfdsp_variants[] = {
    {PFDSP_BUILD_NAME, &pfdsp_mixer_table_build, &pfdsp_carrier_table_build},
};
#define PFDSP_VARIANT_COUNT ((int)(sizeof(pfdsp_variants) / sizeof(pfdsp_variants[0])))

const struct pfdsp_variant *pfdsp_variant_table(int k) {
  return k >= 1 && k <= PFDSP_VARIANT_COUNT ? &pfdsp_variants[k - 1] : NULL;
}

const char *pfdsp_variant_name(int k) {
  return k >= 1 && k <= PFDSP_VARIANT_COUNT ? pfdsp_variants[k - 1].name : NULL;
}

const char *pfdsp_default_variant(void) { return pfdsp_variants[0].name; }

#endif
