/* The public functions of a build that dispatches at run time
   (pffft_dispatch.h): each calls the SIMD variant of its setup, and
   pffft_new_setup() makes the setup with the best variant this CPU runs.
   CMake compiles this file only in such a build, with the compiler's own
   flags (the baseline's). In any other build the file is empty. */

#ifdef PFFFT_DISPATCH

#include "pffft.h"
#include "pffft_double.h"

#define PF_CPU_FEATURES_NO_DETECT /* the bits only: pffft_common.c detects */
#include "pf_cpu_features.h"
#include "pffft_dispatch.h"

#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32)
#  define PFFFT_TABLE_HIDDEN __attribute__((visibility("hidden")))
#else
#  define PFFFT_TABLE_HIDDEN
#endif

/* the features of this CPU (PF_X86_*, PF_ARM_*, PF_RV_* or PF_PPC_*), from
   pffft_common.c, which detects them once */
PFFFT_TABLE_HIDDEN unsigned pffft_priv_cpu_features(void);

/* The variants above the baseline of each precision, in order of
   preference (those of the table, src/variants/<architecture>.cmake, that
   the build compiles): PFFFT_F32_VARIANT_1 to _4 and PFFFT_F64_VARIANT_1 to
   _4 their ids, PFFFT_REQUIRES_<id> their requirements. */
#if defined(PFFFT_F32_VARIANT_5) || defined(PFFFT_F64_VARIANT_5)
#  error "pffft_dispatch.c: at most 4 SIMD variants above the baseline per precision"
#endif
#if defined(PFFFT_VARIANT_1)
#  error "pffft_dispatch.c: PFFFT_VARIANT_1... are now PFFFT_F32_VARIANT_1... and PFFFT_F64_VARIANT_1..., one list per precision"
#endif
#define PFFFT_REQUIRES_OF(id) (PF_VCAT(PFFFT_REQUIRES_, id)) /* A|B: in parentheses */
#define PFFFT_COVERED(id) \
  (((PF_CPU_COMPILED | PF_CPU_RUNTIME_ONLY) & PFFFT_REQUIRES_OF(id)) == PFFFT_REQUIRES_OF(id))
/* a variant whose requirements the compiler's flags here, the baseline's,
   enable already never runs (pffft_dispatch_impl.h); a build by hand where
   that holds for all of them gains nothing (CMake does not dispatch then) */
#if !((defined(PFFFT_F32_VARIANT_1) && !PFFFT_COVERED(PFFFT_F32_VARIANT_1)) || \
      (defined(PFFFT_F32_VARIANT_2) && !PFFFT_COVERED(PFFFT_F32_VARIANT_2)) || \
      (defined(PFFFT_F32_VARIANT_3) && !PFFFT_COVERED(PFFFT_F32_VARIANT_3)) || \
      (defined(PFFFT_F32_VARIANT_4) && !PFFFT_COVERED(PFFFT_F32_VARIANT_4)) || \
      (defined(PFFFT_F64_VARIANT_1) && !PFFFT_COVERED(PFFFT_F64_VARIANT_1)) || \
      (defined(PFFFT_F64_VARIANT_2) && !PFFFT_COVERED(PFFFT_F64_VARIANT_2)) || \
      (defined(PFFFT_F64_VARIANT_3) && !PFFFT_COVERED(PFFFT_F64_VARIANT_3)) || \
      (defined(PFFFT_F64_VARIANT_4) && !PFFFT_COVERED(PFFFT_F64_VARIANT_4)))
#  if defined(_MSC_VER) && !defined(__clang__) /* cl has no #warning */
#    pragma message("warning: runtime SIMD dispatch: the compiler's flags enable every variant already (or none is given, PFFFT_F32_VARIANT_1...): build without PFFFT_DISPATCH and src/variants/")
#  else
#    warning "runtime SIMD dispatch: the compiler's flags enable every variant already (or none is given, PFFFT_F32_VARIANT_1...): build without PFFFT_DISPATCH and src/variants/"
#  endif
#endif

#ifndef PFFFT_COMMON_NO_FLOAT
PFFFT_VARIANT_TABLE_TYPE(pffft_variant_t, PFFFT_Setup, float)
#  define PD_PREFIX pffft_
#  define PD_SETUP PFFFT_Setup
#  define PD_SCALAR float
#  define PD_T pffft_variant_t
#  ifdef PFFFT_F32_VARIANT_1
#    define PD_VARIANT_1 PFFFT_F32_VARIANT_1
#  endif
#  ifdef PFFFT_F32_VARIANT_2
#    define PD_VARIANT_2 PFFFT_F32_VARIANT_2
#  endif
#  ifdef PFFFT_F32_VARIANT_3
#    define PD_VARIANT_3 PFFFT_F32_VARIANT_3
#  endif
#  ifdef PFFFT_F32_VARIANT_4
#    define PD_VARIANT_4 PFFFT_F32_VARIANT_4
#  endif
#  include "pffft_dispatch_impl.h"
#  undef PD_VARIANT_1
#  undef PD_VARIANT_2
#  undef PD_VARIANT_3
#  undef PD_VARIANT_4
#  undef PD_PREFIX
#  undef PD_SETUP
#  undef PD_SCALAR
#  undef PD_T
#endif

#ifndef PFFFT_COMMON_NO_DOUBLE
PFFFT_VARIANT_TABLE_TYPE(pffftd_variant_t, PFFFTD_Setup, double)
#  define PD_PREFIX pffftd_
#  define PD_SETUP PFFFTD_Setup
#  define PD_SCALAR double
#  define PD_T pffftd_variant_t
#  ifdef PFFFT_F64_VARIANT_1
#    define PD_VARIANT_1 PFFFT_F64_VARIANT_1
#  endif
#  ifdef PFFFT_F64_VARIANT_2
#    define PD_VARIANT_2 PFFFT_F64_VARIANT_2
#  endif
#  ifdef PFFFT_F64_VARIANT_3
#    define PD_VARIANT_3 PFFFT_F64_VARIANT_3
#  endif
#  ifdef PFFFT_F64_VARIANT_4
#    define PD_VARIANT_4 PFFFT_F64_VARIANT_4
#  endif
#  include "pffft_dispatch_impl.h"
#  undef PD_VARIANT_1
#  undef PD_VARIANT_2
#  undef PD_VARIANT_3
#  undef PD_VARIANT_4
#  undef PD_PREFIX
#  undef PD_SETUP
#  undef PD_SCALAR
#  undef PD_T
#endif

#else
typedef int pffft_dispatch_empty; /* a translation unit needs a declaration */
#endif /* PFFFT_DISPATCH */
