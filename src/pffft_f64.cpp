// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The translation unit of a copy of pffft for double.

Everything is in `pffft_priv_impl.hpp`. This file adds two functions that only a build without
runtime dispatch has: a hidden name for `pffftd_simd_arch()`, and the deprecated function
`pffftd_zconvolve_no_accu()`. With runtime dispatch, the files `src/variants/<id>_f64.cpp` include
this file too, and compile it for other sets of SIMD instructions (docs/architecture.md).

Dario Mambro (https://github.com/unevens/pffft) adapted Julien Pommier's PFFFT, which has single
precision, to double precision.
*/
#define PFFFT_PRECISION_DOUBLE

// The code of both precisions writes its scalar type as Scalar. If a source writes float in its
// place, the source still compiles here, but the results lose digits, and the tests do not notice
// this everywhere. These warnings find such a float.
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

// What the copy has only without runtime dispatch. The object of the self-test does not have it.
#if !defined(PFFFT_DISPATCH) && !defined(PFFFT_VALIDATE_ONLY)
// `pffft_dispatch_f64.c` and the self-test call pffftd_simd_arch() by a second, hidden name. The
// second name is an alias, so there is no code for it. In an ELF shared library, a call to the
// exported name would go through the PLT, and a new entry of the PLT would move all the code of the
// library.
#if PFFFT_HIDDEN_ALIASES
extern "C" {
const char *pffftd_priv_simd_arch(void) __attribute__((alias("pffftd_simd_arch"), visibility("hidden")));
}
#endif

/// The old name of `pffftd_zconvolve_scale()`. The library keeps it so that programs that were
/// linked with the old name still run.
///
/// @param setup     the setup
/// @param dft_a     a spectrum, in the internal order
/// @param dft_b     a spectrum, in the internal order
/// @param dft_ab    the product, in the internal order
/// @param scaling   a factor for all coefficients
void pffftd_zconvolve_no_accu(const PFFFTD_Setup *setup, const double *dft_a, const double *dft_b, double *dft_ab, double scaling) {
  pffftd_zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

#endif  // !PFFFT_DISPATCH && !PFFFT_VALIDATE_ONLY
