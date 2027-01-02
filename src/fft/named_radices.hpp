// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// SPDX-License-Identifier: NCL

/**
@file
@brief `NamedRadices`: the radices of the named lengths (`named_lengths.hpp`).

The radix of a pass is a value in the setup, so the linker cannot know which kernels a program
needs. If the builder has named the lengths, the compiler can know this: the code here divides them
into factors at compile time, with the functions that the setup uses too. The code that chooses a
kernel for a pass (`passes/passes.hpp`, `split_top.hpp`) leaves out the other radices.
*/

#ifndef PFFFT_FFT_NAMED_RADICES_HPP
#define PFFFT_FFT_NAMED_RADICES_HPP

#include "../pffft_config.h"
#include "factors.hpp"
#include "named_lengths.hpp"
#include "short_lengths.hpp"

namespace {

/// The radices of the passes that the general code of a layout runs. Bit p of a set is set if the
/// set has the radix p.
struct RadixSets
{
  /// The sets for the two kinds of transforms. Bit 0 is set if there is any transform: one of
  /// length 1 has no pass.
  unsigned real, complex;

  /// Says whether real transforms have passes of a radix.
  /// @param p  the radix
  /// @returns true if they do
  constexpr bool has_real(int p) const { return (real >> p & 1U) != 0; }

  /// Says whether complex transforms have passes of a radix.
  /// @param p  the radix
  /// @returns true if they do
  constexpr bool has_complex(int p) const { return (complex >> p & 1U) != 0; }

  /// Says whether the general code of the layout runs any transform.
  /// @returns true if it does
  constexpr bool any() const { return (real | complex) != 0; }
};

/// Makes a set of the radices of a transform.
/// @param factors  the factors of its length
/// @returns the set, with bit 0
constexpr unsigned radix_bits(const Factors& factors)
{
  unsigned bits = 1;
  for (int k = 0; k < factors.count; ++k) bits |= 1U << factors.radix[k];
  return bits;
}

/**
Finds the radices for the lengths of the library.

If the thresholds are constants, the shortest transforms always run by their own functions
(`short_transform.hpp`), which need no kernels. So these lengths do not count then.

@tparam L  the layout
@returns the radices. In a library for all lengths, both sets have all radices.
*/
template <class L> constexpr RadixSets named_radices()
{
  RadixSets sets = {all_lengths ? ~0U : 0U, all_lengths ? ~0U : 0U};
  for_each_named([&](int N, bool real) {
    if (!L::can_get(N, real) || (fixed_thresholds && has_short_functions(N, real))) return;
    int n = N / L::lanes;
    if (real) {
      sets.real |= radix_bits(factorize_real<L>(n, named_radix6_max));
      return;
    }
    sets.complex |= radix_bits(factorize_complex<L>(n));
    // A split transform can begin with factors 8 (Split::split_factors()).
    while (L::has_split_radix8 && n % (8 * L::lanes) == 0) {
      n            /= 8;
      sets.complex |= radix_bits(factorize_complex<L>(n));
    }
  });
  return sets;
}

/// The radices for the lengths of the library in the layout `L`.
template <class L> constexpr RadixSets NamedRadices = named_radices<L>();

}  // namespace

#endif  // PFFFT_FFT_NAMED_RADICES_HPP
