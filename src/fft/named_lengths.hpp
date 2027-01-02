// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// SPDX-License-Identifier: NCL

/**
@file
@brief The lengths that the builder has named, and what they need from a layout.

By default, a library can run transforms of all valid lengths. The builder can name a few lengths
instead (`PFFFT_REAL_LENGTHS` and `PFFFT_COMPLEX_LENGTHS` in `pffft_config.h`). Then the library can
run only these, and the build leaves out the code that none of them needs:

- The layouts (`layout.hpp`) lack a kind of transform, or the split, if no named length needs it
  (`NamedNeeds`).
- The code that chooses a kernel for a pass leaves out the radices that no named length has
  (`named_radices.hpp`).
- If all arrays are small, the library has no code for long transforms (`long_transform_code`), and
  the thresholds are constants (`fixed_thresholds`).

The rest of the code is the same as in a library for all lengths, so the results have the same bits.
docs/tuning.md ("A library for named lengths") has one exception and the other limits.
If the builder names no lengths, nothing is left out.
*/

#ifndef PFFFT_FFT_NAMED_LENGTHS_HPP
#define PFFFT_FFT_NAMED_LENGTHS_HPP

#include "../pffft_config.h"
#include "pffft_types.h"

#include <cstddef>

namespace {

/// The named lengths of real transforms. A 0 is no length.
constexpr int named_real[] = {PFFFT_REAL_LENGTHS};

/// The named lengths of complex transforms. A 0 is no length.
constexpr int named_complex[] = {PFFFT_COMPLEX_LENGTHS};

/// Whether the thresholds are constants, the same on each CPU (`fixed_tuning()` in `api.hpp`). This
/// is so if the builder has named lengths and the library has no code for long transforms. What
/// else the thresholds choose matters little for such a library, so it does without the table of
/// CPUs. Then the length alone decides about the number of lanes and about all kernels.
constexpr bool fixed_thresholds = !all_lengths && !long_transform_code;

/// The value of `radix6_max` in a library with named lengths, in bytes. All rows of the table in
/// `pffft_tuning.h` have this value. The library ignores the one of the caller, because another
/// value can ask for radices that the library lacks.
constexpr size_t named_radix6_max = 32 * 1024;

/// The smallest split_max_real and split_max_complex in `pffft_tuning.h`, in bytes.
constexpr size_t named_split_max = 192 * 1024;

/// Calls a function for each named transform.
/// @tparam Visit  the type of the function
/// @param visit   the function. It is called as `visit(N, real)`.
template <class Visit> constexpr void for_each_named(const Visit& visit)
{
  for (const int N : named_real)
    if (N) visit(N, true);
  for (const int N : named_complex)
    if (N) visit(N, false);
}

/// Says whether the library can run a transform of a valid length.
/// @param N     the length
/// @param real  true for a real transform
/// @returns true if the builder has named the length, or if the library has all lengths
constexpr bool has_length(int N, bool real)
{
  bool found = all_lengths;
  for_each_named([&](int named, bool named_is_real) {
    found = found || (named == N && named_is_real == real);
  });
  return found;
}

/// Finds a named length near `N`.
/// @param N       any number
/// @param real    true for a real transform
/// @param higher  true: the next named length from `N` upwards. False: the next one from `N`
///                downwards, or the smallest one if all are above `N`.
/// @returns the length, or 0 if there is none
constexpr int nearest_named_length(int N, bool real, bool higher)
{
  int above = 0, below = 0, smallest = 0;  // 0: none found yet
  for_each_named([&](int named, bool named_is_real) {
    if (named_is_real != real) return;
    if (named >= N && (!above || named < above)) above = named;
    if (named <= N && named > below) below = named;
    if (!smallest || named < smallest) smallest = named;
  });
  return higher ? above : below ? below : smallest;
}

/**
Says whether a layout can get a transform. `make_setup()` in `api.hpp` chooses the layout.

@param lanes       the number of lanes of the layout
@param has_eight   whether the copy has a layout with eight lanes too
@param eight_real  whether that layout can run real transforms
@param N           the length
@param real        true for a real transform
@returns true if the layout can get it. If both layouts can run the transform, the thresholds choose
         one. Fixed thresholds choose eight lanes.
*/
constexpr bool layout_can_get(int lanes, bool has_eight, bool eight_real, int N, bool real)
{
  const bool eight = has_eight && N % (real ? 128 : 64) == 0 && (!real || eight_real);
  return lanes == 8 ? eight : !eight || !fixed_thresholds;
}

/// What the lengths of a library need from a layout.
struct NamedNeeds
{
  /// Whether there are any real transforms, and any complex ones.
  bool real, complex;

  /// Whether any real transform can be split, and any complex one.
  bool split_real, split_complex;
};

/// Finds out what the lengths of the library need from a layout.
/// @tparam Scalar     float or double
/// @param lanes       the number of lanes of the layout
/// @param has_eight   whether the copy has a layout with eight lanes too
/// @param eight_real  whether that layout can run real transforms
/// @returns the needs. In a library for all lengths, everything is needed.
template <class Scalar>
constexpr NamedNeeds named_needs(int lanes, bool has_eight, bool eight_real)
{
  NamedNeeds needs = {all_lengths, all_lengths, all_lengths, all_lengths};
  for_each_named([&](int N, bool real) {
    if (!layout_can_get(lanes, has_eight, eight_real, N, real)) return;
    const bool large = size_t(N) * (real ? 1 : 2) * sizeof(Scalar) > named_split_max;
    if (real) needs = {true, needs.complex, needs.split_real || large, needs.split_complex};
    else needs = {needs.real, true, needs.split_real, needs.split_complex || large};
  });
  return needs;
}

/// The kind of the transforms in a library with only one kind. An object of this type replaces a
/// variable of the type `pffft_transform_t`. It ignores the value that it gets, and always has the
/// same one. So the compiler leaves out the code for the other kind.
/// @tparam Kind  the value
template <pffft_transform_t Kind> struct OnlyKind
{
  /// Takes the value of a variable, and ignores it.
  constexpr OnlyKind(pffft_transform_t) {}

  /// Gives the value of this kind.
  /// @returns the value
  constexpr operator pffft_transform_t() const { return Kind; }
};

}  // namespace

#endif  // PFFFT_FFT_NAMED_LENGTHS_HPP
