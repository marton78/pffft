/* The SIMD variants of pfdsp (pfdsp.h, pfdsp_dispatch.h): this build holds
   one, the functions as it compiled them, named for the instruction set
   that it targets. */
#include "pfdsp.h"
#include "pfdsp_dispatch.h"

#include <stddef.h>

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
#elif defined(__aarch64__) || defined(__arm64__) || defined(_M_ARM64) || defined(_M_ARM64EC) || \
    defined(__ARM_NEON)
#  define PFDSP_BUILD_NAME "NEON"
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
