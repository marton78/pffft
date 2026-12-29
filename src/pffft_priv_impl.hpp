// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The implementation of one copy of pffft: one precision, one set of SIMD instructions
// (docs/architecture.md). pffft_f32.cpp and pffft_f64.cpp include this file, and each adds what
// only a build without runtime dispatch has.
//
// With PFFFT_VALIDATE_ONLY, the source is the self-test of the copy instead (selftest_f32.cpp,
// selftest_f64.cpp), in an object of its own. A program that links the static library gets this
// object only if it calls the self-test.
//
// A function that is defined in a struct is implicitly inline, and GCC then
// inlines it more often. So the functions of the structs have the mark
// ALWAYS_INLINE or NEVER_INLINE. A function has no mark if it does not matter
// what the compiler does: it runs a few times per transform, or only when a
// setup is made.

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
