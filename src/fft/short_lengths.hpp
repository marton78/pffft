// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The shortest transforms that have functions of their own: the table of their lengths, and what
// the other files need for these functions.
//
// Contract: The table is the only place that has to change if a target gets other lengths. On a
// target without such lengths, and with PFFFT_DISABLE_SHORT_TRANSFORMS, PF_SHORT_TRANSFORMS is 0.
// Then the build has no code for them, no test for them, and no field in a setup.

#ifndef PFFFT_FFT_SHORT_LENGTHS_HPP
#define PFFFT_FFT_SHORT_LENGTHS_HPP

#include "../simd/pf_backend.h"  // IWYU pragma: keep (it can define PFFFT_SIMD_DISABLE)
#include "layout.hpp"

namespace {

template <int... N> struct Lengths
{};

// The table. docs/tuning.md has the reasons for it. Each length costs 1 to 12 KiB of code.
//
// A length can stand here if its passes have the radices 4, 6 and 8 (real transforms) or 3, 4, 6
// and 8 (complex ones), see factors.hpp. The functions need stack for two arrays of the transform,
// so this is only for short ones.
#if defined(PFFFT_DISABLE_SHORT_TRANSFORMS) || defined(PFFFT_SIMD_DISABLE)
#  define PF_SHORT_TRANSFORMS 0
#elif defined(__x86_64__) && defined(__AVX2__)  // with AVX-512 too
#  define PF_SHORT_TRANSFORMS 1
using ShortReal    = Lengths<32, 64, 96, 128, 256>;
using ShortComplex = Lengths<16, 32, 48, 64>;
#elif defined(__aarch64__)
#  define PF_SHORT_TRANSFORMS 1
using ShortReal    = Lengths<32, 64>;
using ShortComplex = Lengths<16, 32, 48, 64>;
#elif defined(__riscv_vector) && \
    (!defined(PFFFT_PRECISION_DOUBLE) || __riscv_v_min_vlen >= 256) /* else slower with GCC 14 */
#  define PF_SHORT_TRANSFORMS 1
using ShortReal    = Lengths<32, 64>;
using ShortComplex = Lengths<16, 32, 48, 64>;
#else
#  define PF_SHORT_TRANSFORMS 0
#endif

#if PF_SHORT_TRANSFORMS
// The functions of a setup for its whole transform, one per direction. Both pointers are null if
// the length has none. e: the twiddles of the setup.
template <class L> struct ShortFunctions
{
  using Scalar   = Scalar_t<L>;
  using Function = void (*)(const Vec_t<L>* e, const Scalar* input, Scalar* output, bool ordered);

  Function forward, backward;
};
#endif

}  // namespace

#endif  // PFFFT_FFT_SHORT_LENGTHS_HPP
