// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The lengths that a transform can have.
//
// Contract: The functions answer for the layout that takes every transform, never for eight
// lanes.

#ifndef PFFFT_FFT_SIZES_HPP
#define PFFFT_FFT_SIZES_HPP

#include "../simd/pf_backend.h"
#include "pffft_types.h"

namespace {

// The smallest length of a transform. All lengths are multiples of it: the steps before and after
// the passes work on blocks of lanes * lanes complex elements, and a real transform of length N
// has N/2 complex elements.
int min_fft_size(pffft_transform_t transform)
{
  constexpr int lanes = PF_OPS::lanes;
  if (transform == PFFFT_REAL) return 2 * lanes * lanes;
  if (transform == PFFFT_COMPLEX) return lanes * lanes;
  return 1;
}

// The largest length of a transform. It is a power of 2, so both kinds of transform can have it.
constexpr int max_fft_size = 1 << 26;

// Divides n by p as often as this leaves no remainder. Returns how often.
constexpr int divide_out(int& n, int p)
{
  int count = 0;
  for (; n % p == 0; n /= p) ++count;
  return count;
}

// Whether a transform can have the length N: the smallest length times a product of 2, 3 and 5, and
// at most max_fft_size.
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

// The valid length next to N, above N or below it. N itself if it is valid, and the smallest length
// if N is below that. If N is above max_fft_size, no valid length is above N: the function returns
// 0 then, or max_fft_size as the length below N.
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
