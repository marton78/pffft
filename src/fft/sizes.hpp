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

#include "../simd/pf_backend.h"
#include "pffft_types.h"

namespace {

/// Says how short a transform can be. All valid lengths are multiples of this one.
/// @param transform  real or complex
/// @returns the smallest valid length, or 1 if `transform` is neither of the two
int min_fft_size(pffft_transform_t transform)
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

/// Says whether a transform can have the length `N`.
/// @param N          any number
/// @param transform  real or complex
/// @returns true if the length is valid
bool is_valid_size(int N, pffft_transform_t transform)
{
  const int N_min = min_fft_size(transform);
  if (N <= 0 || N > max_fft_size || N % N_min != 0) return false;
  int rest = N / N_min;
  divide_out(rest, 5);
  divide_out(rest, 3);
  divide_out(rest, 2);
  return rest == 1;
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
  const int N_min = min_fft_size(transform);
  if (N > max_fft_size) return higher ? 0 : max_fft_size;
  if (N < N_min) N = N_min;
  const int step = higher ? N_min : -N_min;
  N              = higher ? N_min * ((N + N_min - 1) / N_min) : N_min * (N / N_min);
  while (!is_valid_size(N, transform)) N += step;
  return N;
}

}  // namespace

#endif  // PFFFT_FFT_SIZES_HPP
