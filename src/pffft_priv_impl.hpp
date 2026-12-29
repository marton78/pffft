// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The implementation of one copy of pffft: one precision, one set of SIMD instructions.

`pffft_f32.cpp` and `pffft_f64.cpp` include this file, and each adds what only a build without
runtime dispatch has (docs/architecture.md). This file has no code of its own. It includes the C
functions of the copy (`fft/api.hpp`). With runtime dispatch, it also includes the table of these
functions (`dispatch/pffft_dispatch_variant.hpp`).

With `PFFFT_VALIDATE_ONLY`, the source is the self-test of the copy instead of the transforms. The
self-test has an object of its own (`selftest/selftest_simd.hpp` says why).

**Inlining in structs.** A function that is defined in a struct is implicitly inline, and GCC then
inlines it more often. So the functions of the structs of the transforms have the mark
`ALWAYS_INLINE` or `NEVER_INLINE` (`pffft_config.h`). A function has no mark if it does not matter
whether the compiler inlines it: the function runs only a few times per transform, or only when a
setup is made.
*/

#ifndef PFFFT_PRIV_IMPL_HPP
#define PFFFT_PRIV_IMPL_HPP

#include "pffft_config.h"  // IWYU pragma: keep (before the headers of the system)

#ifdef PFFFT_VALIDATE_ONLY
#  include "selftest/selftest_simd.hpp"  // IWYU pragma: keep
#else
#  include "fft/api.hpp"  // IWYU pragma: keep
#endif

#ifdef PFFFT_DISPATCH
#  include "dispatch/pffft_dispatch_variant.hpp"
#endif

#endif  // PFFFT_PRIV_IMPL_HPP
