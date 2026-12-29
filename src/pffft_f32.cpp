// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// pffft for float: the copies for this precision (docs/architecture.md)

#include "pffft_config.h"  // IWYU pragma: keep
#include "pffft_priv_impl.hpp"  // IWYU pragma: keep
#include "pffft.h"  // IWYU pragma: keep (builds which do not dispatch)

// the public functions' companions (not in the object of the self-test)
#if !defined(PFFFT_DISPATCH) && !defined(PFFFT_VALIDATE_ONLY)
// for pffft_dispatch_f32.c and the self-test: one of the functions above under a hidden
// name (an alias: no code). In an ELF shared library their calls to the exported
// name would go through the PLT, whose new entries would move all the code.
#if PFFFT_HIDDEN_ALIASES
extern "C" {
const char *pffft_priv_simd_arch(void) __attribute__((alias("pffft_simd_arch"), visibility("hidden")));
}
#endif

// deprecated synonym for pffft_zconvolve_scale() -- kept for ABI compatibility
void pffft_zconvolve_no_accu(const PFFFT_Setup *setup, const float *dft_a, const float *dft_b, float *dft_ab, float scaling) {
  pffft_zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

#endif  // !PFFFT_DISPATCH && !PFFFT_VALIDATE_ONLY
