// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The translation unit of a copy of pffft for float.

Everything is in `pffft_priv_impl.hpp`. This file adds two functions that only a build without
runtime dispatch has: a hidden name for `pffft_simd_arch()`, and the deprecated function
`pffft_zconvolve_no_accu()`. With runtime dispatch, the files `src/variants/<id>_f32.cpp` include
this file too, and compile it for other sets of SIMD instructions (docs/architecture.md).
*/

#include "pffft_config.h"  // IWYU pragma: keep
#include "pffft_priv_impl.hpp"  // IWYU pragma: keep
#include "pffft.h"  // IWYU pragma: keep (builds which do not dispatch)

// What the copy has only without runtime dispatch. The object of the self-test does not have it.
#if !defined(PFFFT_DISPATCH) && !defined(PFFFT_VALIDATE_ONLY)
// `pffft_dispatch_f32.c` and the self-test call pffft_simd_arch() by a second, hidden name. The
// second name is an alias, so there is no code for it. In an ELF shared library, a call to the
// exported name would go through the PLT, and a new entry of the PLT would move all the code of the
// library.
#if PFFFT_HIDDEN_ALIASES
extern "C" {
const char *pffft_priv_simd_arch(void) __attribute__((alias("pffft_simd_arch"), visibility("hidden")));
}
#endif

/// The old name of `pffft_zconvolve_scale()`. The library keeps it so that programs that were
/// linked with the old name still run.
///
/// @param setup     the setup
/// @param dft_a     a spectrum, in the internal order
/// @param dft_b     a spectrum, in the internal order
/// @param dft_ab    the product, in the internal order
/// @param scaling   a factor for all coefficients
void pffft_zconvolve_no_accu(const PFFFT_Setup *setup, const float *dft_a, const float *dft_b, float *dft_ab, float scaling) {
  pffft_zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

#endif  // !PFFFT_DISPATCH && !PFFFT_VALIDATE_ONLY
