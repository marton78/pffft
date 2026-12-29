// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// Dario Mambro (https://github.com/unevens/pffft) adapted Julien Pommier's
// PFFFT, which has single precision, to double precision.

// pffft for double: the copies for this precision (docs/architecture.md)
#define PFFFT_PRECISION_DOUBLE

// the code of both precisions writes its scalar type as Scalar. A float in
// its place compiles here too and loses digits, and the tests do not notice
// it everywhere: these warnings do
#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic warning "-Wimplicit-float-conversion"
#elif defined(__GNUC__)
#  pragma GCC diagnostic push
#  pragma GCC diagnostic warning "-Wfloat-conversion"
#endif

#include "pffft_config.h"  // IWYU pragma: keep
#include "pffft_priv_impl.hpp"  // IWYU pragma: keep
#include "pffft_double.h"  // IWYU pragma: keep (builds which do not dispatch)

#if defined(__clang__)
#  pragma clang diagnostic pop
#elif defined(__GNUC__)
#  pragma GCC diagnostic pop
#endif

// the public functions' companions (not in the object of the self-test)
#if !defined(PFFFT_DISPATCH) && !defined(PFFFT_VALIDATE_ONLY)
// for pffft_dispatch_f64.c and the self-test: one of the functions above under a
// hidden name (an alias: no code). In an ELF shared library their calls to the exported
// name would go through the PLT, whose new entries would move all the code.
#if PFFFT_HIDDEN_ALIASES
extern "C" {
const char *pffftd_priv_simd_arch(void) __attribute__((alias("pffftd_simd_arch"), visibility("hidden")));
}
#endif

// deprecated synonym for pffftd_zconvolve_scale() -- kept for ABI compatibility
void pffftd_zconvolve_no_accu(const PFFFTD_Setup *setup, const double *dft_a, const double *dft_b, double *dft_ab, double scaling) {
  pffftd_zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

#endif  // !PFFFT_DISPATCH && !PFFFT_VALIDATE_ONLY
