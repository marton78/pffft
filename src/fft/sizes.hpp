// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief Says which lengths a transform can have.

The C functions `pffft_min_fft_size()`, `pffft_is_valid_size()` and `pffft_nearest_transform_size()`
call the functions of this file (`api.hpp`). When a program makes a setup, `make_setup()` in
`api.hpp` calls `is_valid_size()` too, so all other code can rely on a valid length.

A valid length is the smallest length times a product of factors 2, 3 and 5, and at most
`max_fft_size`. The smallest length depends on the number of lanes, v. The steps before and after
the passes work on blocks of v x v complex numbers, so an array must consist of whole blocks:

                 smallest length    v = 4    v = 1
    complex      v * v              16       1
    real         2 * v * v          32       2

A real transform of N numbers is handled as N/2 complex numbers, so its smallest length is twice as
large.

v is always the number of lanes of the main layout, which can run every transform. Some copies have
a second layout with eight lanes. It can run only some of the valid lengths, but this does not
matter here.
*/

#ifndef PFFFT_FFT_SIZES_HPP
#define PFFFT_FFT_SIZES_HPP

#include "../pffft_config.h"
#include "../simd/pf_backend.h"
#include "named_lengths.hpp"
#include "pffft_types.h"

namespace {

/// Says how short a transform can be. All valid lengths are multiples of this one.
/// @param transform  real or complex
/// @returns the smallest valid length, or 1 if `transform` is neither of the two
constexpr int min_fft_size(pffft_transform_t transform)
{
  constexpr int lanes = PF_OPS::lanes;
  if (transform == PFFFT_REAL) return 2 * lanes * lanes;
  if (transform == PFFFT_COMPLEX) return lanes * lanes;
  return 1;
}

/// The largest length of a transform. It is a power of 2, so real and complex transforms can have
/// it.
constexpr int max_fft_size = 1 << 26;

/// Divides `n` by `p` as often as there is no remainder.
/// @param n  the number, not 0. The function changes it to the quotient.
/// @param p  the divisor
/// @returns how often the function has divided
constexpr int divide_out(int& n, int p)
{
  int count = 0;
  for (; n % p == 0; n /= p) ++count;
  return count;
}

/// Says whether a number has no prime factors but 2, 3 and 5.
/// @param n  the number, not 0. The function divides it by these factors.
/// @returns true if it has no others
constexpr bool has_valid_factors(int& n)
{
  divide_out(n, 5);
  divide_out(n, 3);
  divide_out(n, 2);
  return n == 1;
}

/// Says whether a transform can have the length `N`.
/// @param N          any number
/// @param transform  real or complex
/// @returns true if the length is valid
bool is_valid_size(int N, pffft_transform_t transform)
{
  if constexpr (!all_lengths) return has_length(N, transform == PFFFT_REAL);
  const int N_min = min_fft_size(transform);
  if (N <= 0 || N > max_fft_size || N % N_min != 0) return false;
  int rest = N / N_min;
  return has_valid_factors(rest);
}

/// Finds a valid length near `N`.
/// @param N          any number
/// @param transform  real or complex
/// @param higher     true: look for a length above `N`; false: look for one below `N`
/// @returns `N` if it is valid, else the next valid length in this direction. If `N` is less than
///          the smallest valid length, that one. If `N` is above `max_fft_size`, no valid length is
///          above `N`. The result is then 0, or `max_fft_size` as the next length below `N`.
int nearest_transform_size(int N, pffft_transform_t transform, bool higher)
{
  if constexpr (!all_lengths) return nearest_named_length(N, transform == PFFFT_REAL, higher);
  const int N_min = min_fft_size(transform);
  if (N > max_fft_size) return higher ? 0 : max_fft_size;
  if (N < N_min) N = N_min;
  const int step = higher ? N_min : -N_min;
  N              = higher ? N_min * ((N + N_min - 1) / N_min) : N_min * (N / N_min);
  while (!is_valid_size(N, transform)) N += step;
  return N;
}

/// Says whether a named length is valid. `is_valid_size()` is no `constexpr` function, because GCC
/// would inline it into `pffft_new_setup()` then, and change the default build.
/// @param N          the length, not 0
/// @param transform  real or complex
/// @returns true if the length is valid
constexpr bool is_valid_name(int N, pffft_transform_t transform)
{
  return N <= max_fft_size && N % min_fft_size(transform) == 0 && has_valid_factors(N);
}

/// Stops the compiler if the builder has named a length that is not valid. The message of the
/// compiler shows the length, as the argument of this template.
/// @tparam N          the length, or 0
/// @tparam Transform  real or complex
template <int N, pffft_transform_t Transform> struct CheckNamedLength
{
  static_assert(N == 0 || is_valid_name(N, Transform),
                "PFFFT_LENGTHS: not a valid length. Real lengths are multiples of 32 and complex "
                "ones of 16 (of 2 and 1 in scalar code with one lane), at most 2^26, and have no "
                "prime factors but 2, 3 and 5");
};

/// Checks some lengths.
/// @tparam Transform  real or complex
/// @tparam N          the lengths
/// @returns true, or the program does not compile
template <pffft_transform_t Transform, int... N> constexpr bool check_named_lengths()
{
  return (... && (sizeof(CheckNamedLength<N, Transform>) > 0));
}

static_assert(check_named_lengths<PFFFT_REAL, PFFFT_REAL_LENGTHS>());
static_assert(check_named_lengths<PFFFT_COMPLEX, PFFFT_COMPLEX_LENGTHS>());

}  // namespace

#endif  // PFFFT_FFT_SIZES_HPP
