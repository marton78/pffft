/* Internal: pffft_priv_impl.hpp as one SIMD variant of a build that
   dispatches at run time (pffft_dispatch.h). Included by
   pffft_precision_impl.hpp in place of pffft_priv_impl.hpp, after the names
   (pffft_names.h, with the variant's prefix), SETUP_STRUCT,
   PFFFT_VARIANT_TABLE_T and PFFFT_VARIANT_REQUIRES. This copy's functions
   are hidden: pffft_dispatch_impl.h has the public ones. The head of its
   setups (pffft_setup_head.h) points to the table of the variant, defined at the end. */

/* pf_cpu_features.h: included by pffft_precision_impl.hpp */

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
   feature comes from the baseline's flags (CMAKE_CXX_FLAGS). */
#if defined(PFFFT_VARIANT_NAMED) && \
    ((PF_CPU_COMPILED & ~(PFFFT_VARIANT_REQUIRES)) != 0 || PF_CPU_COMPILED_OTHER != 0)
#  warning \
      "a SIMD variant (src/variants/): its flags enable CPU features beyond its requirements, or one that pffft does not detect; it runs only where the baseline's flags enable them too"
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

#include "pffft_priv_impl.hpp"

#ifndef PFFFT_VALIDATE_ONLY /* the object of the self-test has no table */

/* the table of this variant (pffft_dispatch.h), stored in every setup it
   makes, for pffft_dispatch_impl.h */
/* NOLINTNEXTLINE(readability-identifier-naming): C files use this name too */
PFFFT_VARIANT_TABLE_TYPE(PFFFT_VARIANT_TABLE_T, SETUP_STRUCT, Scalar)
extern "C" const PFFFT_VARIANT_TABLE_T PF_VNAME(table);

/* a setup of this copy, with four or with eight lanes: both have the same head
   (pffft_setup_head.h), which gets the table of this variant */
static SETUP_STRUCT* variant_new_setup_tuned(int N, pffft_transform_t transform,
                                             const pffft_tuning_t* tuning)
{
  SETUP_STRUCT* s = PF_VNAME(priv_new_setup_tuned)(N, transform, tuning);
  if (s) ((pffft_setup_head*) s)->variant = &PF_VNAME(table);
  return s;
}

const PFFFT_VARIANT_TABLE_T PF_VNAME(table) = {
    PF_VNAME(simd_arch),       variant_new_setup_tuned,
    PF_VNAME(destroy_setup),   PF_VNAME(default_tuning),
    PF_VNAME(transform),       PF_VNAME(transform_ordered),
    PF_VNAME(zreorder),        PF_VNAME(zconvolve_accumulate),
    PF_VNAME(zconvolve_scale), PF_VNAME(zconvolve),
    PF_VNAME(zconvert_zp),     PF_VNAME(zconvolve_zp),
    PF_VNAME(simd_size),       PF_VNAME(min_fft_size),
    PF_VNAME(is_valid_size),   PF_VNAME(nearest_transform_size),
    PFFFT_VARIANT_REQUIRES,    PF_CPU_COMPILED,
    PF_CPU_COMPILED_OTHER,     PFFFT_VARIANT_NAME};

#endif /* !PFFFT_VALIDATE_ONLY */

#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32)
#  pragma GCC visibility pop
#endif
