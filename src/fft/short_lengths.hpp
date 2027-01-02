// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The table of the shortest lengths, whose transforms have functions of their own.

On some targets, the shortest transforms do not run the general code, but functions that are
compiled for one length and one direction (`short_transform.hpp`). This file says which lengths
these are. It is a file of its own, because `setup.hpp` needs it too: a setup has a pointer to these
functions, of the type `ShortFunctions`.

This table is the only place that has to change if a target gets other lengths. The macro
`PF_SHORT_TRANSFORMS` is 1 if the target has such functions. If it is 0, the build has no code for
them, no test for them, and no field for them in a setup. The builder can switch them off with
`PFFFT_DISABLE_SHORT_TRANSFORMS`.
*/

#ifndef PFFFT_FFT_SHORT_LENGTHS_HPP
#define PFFFT_FFT_SHORT_LENGTHS_HPP

#include "../simd/pf_backend.h"  // IWYU pragma: keep (it can define PFFFT_SIMD_DISABLE)
#include "layout.hpp"

namespace {

/// A list of lengths, as a type.
/// @tparam N  the lengths
template <int... N> struct Lengths
{};

// The table: ShortReal has the lengths of the real transforms, ShortComplex those of the complex
// ones. docs/tuning.md ("The shortest transforms") has the reasons for them. Each length costs 1 to
// 12 KiB of code with four lanes, and up to 21 KiB with eight.
//
// A length can stand here if the passes of its transform have only the radices 4, 6 and 8 (real) or
// 3, 4, 6 and 8 (complex). `factors.hpp` says which radices a length has. The functions need room
// for two arrays of the transform on the stack, so they are only for short lengths.
#if defined(PFFFT_DISABLE_SHORT_TRANSFORMS) || defined(PFFFT_SIMD_DISABLE)
#  define PF_SHORT_TRANSFORMS 0
#elif defined(__x86_64__) && defined(__AVX2__)  // with AVX-512 too
#  define PF_SHORT_TRANSFORMS 1
/// The lengths of real transforms with functions of their own.
using ShortReal = Lengths<32, 64, 96, 128, 256>;

/// The lengths of complex transforms with functions of their own.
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

#if !PF_SHORT_TRANSFORMS
using ShortReal    = Lengths<>;
using ShortComplex = Lengths<>;
#endif

/// Says whether a list has a length. The first argument is the list, a `Lengths` object.
/// @tparam N      the lengths of the list
/// @param length  the length
/// @returns true if the list has it
template <int... N> constexpr bool in_list(Lengths<N...>, [[maybe_unused]] int length)
{
  return (... || (length == N));
}

/// Says whether a length has functions of its own.
/// @param N     the length
/// @param real  true for a real transform
/// @returns true if it has
constexpr bool has_short_functions(int N, bool real)
{
  return real ? in_list(ShortReal{}, N) : in_list(ShortComplex{}, N);
}

#if PF_SHORT_TRANSFORMS
/// The two functions of a setup that run its whole transform. Both pointers are null if the length
/// has no such functions, or if the setup cannot use them.
/// @tparam L  the layout
template <class L> struct ShortFunctions
{
  using Scalar = Scalar_t<L>;

  /// The type of these functions.
  ///
  /// `e` are the twiddles of the setup, `input` and `output` the arrays of the transform. `ordered`
  /// is true if the spectrum is in the canonical order.
  using Function = void (*)(const Vec_t<L>* e, const Scalar* input, Scalar* output, bool ordered);

  /// The functions for the two directions.
  Function forward, backward;
};
#endif

}  // namespace

#endif  // PFFFT_FFT_SHORT_LENGTHS_HPP
