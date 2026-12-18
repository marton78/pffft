/* Internal: pffft_priv_impl.h as one SIMD variant of a build that
   dispatches at run time (pffft_dispatch.h). Included by
   pffft_precision_impl.h in place of pffft_priv_impl.h, after the names
   (pffft_names.h, with the variant's prefix), SETUP_STRUCT,
   PFFFT_VARIANT_TABLE_T and PFFFT_VARIANT_REQUIRES. This copy's functions
   are hidden: pffft_dispatch.c has the public ones. Its setups begin with
   the table of the variant, defined at the end. */

#define PF_CPU_FEATURES_NO_DETECT /* the bits only: pffft_common.c detects */
#include "pf_cpu_features.h"

#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32)
#  pragma GCC visibility push(hidden)
#endif

/* A variant's requirements (PFFFT_REQUIRES_<id>, from
   src/variants/<arch>.cmake): the compiler's flags must enable every one
   of them, the variant's flags of that file, but those the CPU is only
   asked for (PF_CPU_RUNTIME_ONLY). */
#if defined(PFFFT_VARIANT_NAMED) && (PFFFT_VARIANT_REQUIRES) + 0 == 0
#  error "a SIMD variant (src/variants/) compiled without PFFFT_REQUIRES_<id>, its requirements"
#endif
#if ((PF_CPU_COMPILED | PF_CPU_RUNTIME_ONLY) & (PFFFT_VARIANT_REQUIRES)) != (PFFFT_VARIANT_REQUIRES)
#  error "a SIMD variant (src/variants/) compiled without its flags (src/variants/<arch>.cmake)"
#endif
/* ... and nothing beyond: the requirements must name every feature the
   flags enable, those they imply included (-mavx -mfma enables SSE3 to
   SSE4.2 and POPCNT too), and the flags none that pffft does not detect. A
   variant that has more runs only where the baseline's flags enable it too
   (pffft_dispatch_impl.h): the warning says so, also where the extra
   feature comes from the baseline's flags (CMAKE_C_FLAGS). */
#if defined(PFFFT_VARIANT_NAMED) && \
    ((PF_CPU_COMPILED & ~(PFFFT_VARIANT_REQUIRES)) != 0 || PF_CPU_COMPILED_OTHER != 0)
#  if defined(_MSC_VER) && !defined(__clang__) /* cl has no #warning */
#    pragma message("warning: a SIMD variant (src/variants/): its flags enable CPU features beyond its requirements, or one that pffft does not detect; it runs only where the baseline's flags enable them too")
#  else
#    warning "a SIMD variant (src/variants/): its flags enable CPU features beyond its requirements, or one that pffft does not detect; it runs only where the baseline's flags enable them too"
#  endif
#endif

/* its name: the backend's, then its id (AVX/x86_64_v3); the baseline's is
   the backend's (SSE2) */
#ifdef PFFFT_VARIANT_NAMED
#  define PFFFT_VARIANT_NAME VARCH "/" PF_VSTR(PFFFT_VARIANT_ID)
#else
#  define PFFFT_VARIANT_NAME VARCH
#endif
#undef PFFFT_EXPORT
#define PFFFT_EXPORT
#define PFFFT_SETUP_EXTRA const void *variant;
void FUNC_DESTROY(SETUP_STRUCT *s); /* new_setup() calls it before its definition */

#include "pffft_priv_impl.h"

/* the table of this variant (pffft_dispatch.h), stored in every setup it
   makes, for pffft_dispatch.c */
PFFFT_VARIANT_TABLE_TYPE(PFFFT_VARIANT_TABLE_T, SETUP_STRUCT, float)
extern const PFFFT_VARIANT_TABLE_T PF_VNAME(table);
typedef char PF_VNAME(setup_variant_first)[offsetof(SETUP_STRUCT, variant) == 0 ? 1 : -1];

static SETUP_STRUCT *variant_new_setup_tuned(int N, pffft_transform_t transform, const pffft_tuning_t *tuning) {
  SETUP_STRUCT *s = FUNC_NEW_SETUP_TUNED(N, transform, tuning);
  if (s) s->variant = &PF_VNAME(table);
  return s;
}

const PFFFT_VARIANT_TABLE_T PF_VNAME(table) = {
  FUNC_SIMD_ARCH, variant_new_setup_tuned, FUNC_DESTROY, FUNC_DEFAULT_TUNING,
  FUNC_TRANSFORM_UNORDRD, FUNC_TRANSFORM_ORDERED, FUNC_ZREORDER,
  FUNC_ZCONVOLVE_ACCUMULATE, FUNC_ZCONVOLVE_SCALE, FUNC_ZCONVOLVE, FUNC_ZCONVERT_ZP, FUNC_ZCONVOLVE_ZP,
  FUNC_SIMD_SIZE, FUNC_MIN_FFT_SIZE, FUNC_IS_VALID_SIZE, FUNC_NEAREST_SIZE,
  FUNC_VALIDATE_SIMD_A, FUNC_VALIDATE_SIMD_EX,
  PFFFT_VARIANT_REQUIRES, PF_CPU_COMPILED, PF_CPU_COMPILED_OTHER, PFFFT_VARIANT_NAME
};

#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32)
#  pragma GCC visibility pop
#endif
