// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief What a copy of pffft needs for runtime dispatch: the check of its compiler flags, and its
table.

`pffft_priv_impl.hpp` includes this file in a build that dispatches at run time (PFFFT_DISPATCH,
`pffft_dispatch.h`). The table has the functions of the copy, and `pffft_dispatch_impl.h` calls them
through the table. The head of each setup that the copy makes (`pffft_setup_head.h`) points to the
table. The check stops the build, or warns, if the flags of the compiler do not fit the requirements
of the variant.

Without PFFFT_DISPATCH, this file is empty.
*/

#ifndef PFFFT_DISPATCH_VARIANT_HPP
#define PFFFT_DISPATCH_VARIANT_HPP

#ifdef PFFFT_DISPATCH

#  include "../pf_concat.h"
#  include "../pffft_config.h"
#  include "../pffft_names.h"
#  include "pffft_variants.h"  // the list of the build (pffft_dispatch.h)
#  ifndef PFFFT_VALIDATE_ONLY
#    include "../fft/api.hpp"
#    include "../fft/layout.hpp"
#    include "../pffft_setup_head.h"  // IWYU pragma: keep (the fields of SETUP_STRUCT)
#    include "../simd/pf_backend.h"
#    include "pffft_dispatch.h"
#  endif

#  define PF_CPU_FEATURES_NO_DETECT  // the bits only: pffft_common.c detects
#  include "../cpu_features/pf_cpu_features.h"

// PFFFT_VARIANT_REQUIRES: the requirements of this copy. For a variant, they are those of
// src/variants/<arch>.cmake. The baseline has none.
#  ifdef PFFFT_VARIANT_ID
#    define PFFFT_VARIANT_REQUIRES PF_VCAT(PFFFT_REQUIRES_, PFFFT_VARIANT_ID)
#  else
#    define PFFFT_VARIANT_REQUIRES 0u
#  endif

// A variant must have its requirements (PFFFT_REQUIRES_<id> in pffft_variants.h). The flags of the
// variant (src/variants/<arch>.cmake) must enable every one of them, except those that only the CPU
// must have (PF_CPU_RUNTIME_ONLY).
#  if defined(PFFFT_VARIANT_ID) && (PFFFT_VARIANT_REQUIRES) + 0 == 0
#    error \
        "a SIMD variant (src/variants/) without its requirements, PFFFT_REQUIRES_<id> in pffft_variants.h"
#  endif

#  if ((PF_CPU_COMPILED | PF_CPU_RUNTIME_ONLY) & (PFFFT_VARIANT_REQUIRES)) != \
      (PFFFT_VARIANT_REQUIRES)
#    error "a SIMD variant (src/variants/) compiled without its flags (src/variants/<arch>.cmake)"
#  endif

// The flags must also enable nothing beyond the requirements. So the requirements must name every
// feature that the flags enable, including the features that a flag implies: -mavx -mfma enables
// SSE3 to SSE4.2 and POPCNT too. The flags must not enable a feature that pffft does not detect. A
// variant whose flags enable more runs only where the flags of the baseline enable the extra
// features too (pffft_dispatch_impl.h). The warning says so, also if the extra feature comes from
// the flags of the baseline (CMAKE_CXX_FLAGS).
#  if defined(PFFFT_VARIANT_ID) && \
      ((PF_CPU_COMPILED & ~(PFFFT_VARIANT_REQUIRES)) != 0 || PF_CPU_COMPILED_OTHER != 0)
#    warning \
        "a SIMD variant (src/variants/): its flags enable CPU features beyond its requirements, or one that pffft does not detect; it runs only where the baseline's flags enable them too"
#  endif

#  ifndef PFFFT_VALIDATE_ONLY  // the object of the self-test has no table

// PFFFT_VARIANT_NAME: the name of the copy. It is the name of the backend. For a variant, the id
// follows (SSE2, AVX/x86_64_v3).
#    ifdef PFFFT_VARIANT_ID
#      define PFFFT_VARIANT_NAME VARCH "/" PF_VSTR(PFFFT_VARIANT_ID)
#    else
#      define PFFFT_VARIANT_NAME VARCH
#    endif

// PFFFT_VARIANT_TABLE_T: the type of the table of this precision
#    ifdef PFFFT_PRECISION_DOUBLE
#      define PFFFT_VARIANT_TABLE_T pffftd_variant_t
#    else
#      define PFFFT_VARIANT_TABLE_T pffft_variant_t
#    endif

// NOLINTNEXTLINE(readability-identifier-naming): C files use this name too
PFFFT_VARIANT_TABLE_TYPE(PFFFT_VARIANT_TABLE_T, SETUP_STRUCT, Scalar)
PF_EXTERN_C const PFFFT_VARIANT_TABLE_T PF_VNAME(table);

/// Makes a setup of this copy and writes the table of this copy into its head. The setup has four
/// or eight lanes. Both kinds have the same head (`pffft_setup_head.h`).
///
/// @param N          the length
/// @param transform  real or complex
/// @param tuning     the thresholds, or a null pointer for the default ones
/// @returns the setup, or a null pointer as `priv_new_setup_tuned()` does
static SETUP_STRUCT* variant_new_setup_tuned(int N, pffft_transform_t transform,
                                             const pffft_tuning_t* tuning)
{
  SETUP_STRUCT* s = PF_VNAME(priv_new_setup_tuned)(N, transform, tuning);
  if (s) s->variant = &PF_VNAME(table);
  return s;
}

/// The table of this copy, in the order of the fields of `PFFFT_VARIANT_TABLE_TYPE`.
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

#  endif  // !PFFFT_VALIDATE_ONLY

#endif  // PFFFT_DISPATCH

#endif  // PFFFT_DISPATCH_VARIANT_HPP
