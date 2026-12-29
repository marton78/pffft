// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The factors of the length of a transform.
//
// Contract: The functions run when a setup is made. The length has no prime factor above 5
// (is_valid_size).

#ifndef PFFFT_FFT_FACTORS_HPP
#define PFFFT_FFT_FACTORS_HPP

#include "layout.hpp"
#include "sizes.hpp"

#include <cassert>
#include <cstddef>

// The factors of a transform. n is the length in vectors: complex ones for a
// complex transform, real ones for a real transform. It is the product of the
// factors.
//
// The complex transforms and the backward real one run the passes in the
// order of the list, the forward real transform in the reverse order.
// l1 and ido of a pass are the same in all transforms (Factors::for_each_pass).

namespace {

// The factors of the length of a transform: 2, 3, 4, 5, 6 or 8 each. Each factor is the radix of a
// pass.
struct Factors
{
  // A transform has at most 16 factors: at most one of them is a 2 (RadixCounts), and 2 * 3^16 is
  // more than max_fft_size. The list has more places than that: with 16, GCC unrolls the loops over
  // the list.
  static constexpr int max_count = 23;
  static_assert(max_fft_size < 2 * 43046721LL,
                "3^16 = 43046721: a transform can have more factors");

  int length, count = 0;
  int radix[max_count] = {};  // A constant needs a value in each element.

  // a factor and how often it is in the list one after the other
  struct Repeated
  {
    int radix, copies;
  };

  // the factors of n in the order of `parts`. Their product is n.
  template <int Parts> constexpr Factors(int n, const Repeated (&parts)[Parts]) : length(n)
  {
    [[maybe_unused]] int product = 1;
    for (const Repeated& part : parts) {
      assert(part.copies >= 0 && count + part.copies <= max_count);
      for (int i = 0; i < part.copies; ++i) {
        radix[count++]  = part.radix;
        product        *= part.radix;
      }
    }
    assert(product == n);
  }

  // Calls visit(ip, l1, ido) for each pass, in the order of the factors:
  //   ip   the radix of the pass
  //   l1   the product of the factors before ip
  //   ido  the product of the factors after ip
  template <class Visit> constexpr void for_each_pass(const Visit& visit) const
  {
    int l1 = 1;
    for (int k = 0; k < count; ++k) {
      const int ip = radix[k];
      visit(ip, l1, length / (l1 * ip));
      l1 *= ip;
    }
  }
};

// How often 4, 2, 3 and 5 divide n, in this order: the 4s come first, so at most one 2 is left.
struct RadixCounts
{
  int fours, twos, threes, fives;

  constexpr explicit RadixCounts(int n)
  : fours(divide_out(n, 4))
  , twos(divide_out(n, 2))
  , threes(divide_out(n, 3))
  , fives(divide_out(n, 5))
  {
    assert(n == 1);
  }
};

// The order of the factors, of a real transform and of a complex one.
//
// A radix-8 pass takes the place of a 2 and a 4, and a radix-6 pass that of a 2 and a 3. This saves
// one pass over the data. There is at most one such pass, and it is always the last one. There ido
// is 1, so the pass needs no twiddles. More radix-8 passes would have twiddles, and transforms with
// them are slower (docs/tuning.md). The reason is probably that a butterfly of radix 8 with 7
// products by twiddles needs about 40 vectors at a time.
//
// The order decides how the results are rounded. A change of the order changes their last bits.

// The factors of a real transform of n vectors, for example [4, 3, 5, 8]. If there is a 2 and a 4,
// the last pass has radix 8 or 6. It has radix 6 if there is a 3 and an array of the transform
// takes at most radix6_max bytes (pffft_tuning_t). In the cache the 6 is faster, out of the cache
// slower (docs/tuning.md).
//
// The 3s and 5s come after the 4s. Their ido is even if an 8 or a 6 follows, else odd. A 2 without
// a 4, which only one lane has, is the first factor.
template <class L>
constexpr Factors factorize_real(int n, size_t radix6_max)
{
  const RadixCounts       c(n);
  const bool              merge   = c.twos && c.fours;
  const bool              six     = merge && c.threes && size_t(n) * sizeof(Vec_t<L>) <= radix6_max;
  const bool              eight   = merge && !six;
  const Factors::Repeated order[] = {
      {2, c.twos - six - eight},
      {4,      c.fours - eight},
      {3,       c.threes - six},
      {5,              c.fives},
      {6,                  six},
      {8,                eight}
  };
  return Factors(n, order);
}

// The factors of a complex transform of n vectors, for example [5, 3, 4, 6]. The last pass has
// radix 6 if there is a 2 and a 3, and radix 8 if there is a 2 and a 4 but no 3. Only one lane has
// lengths with a 2 but neither a 3 nor a 4: the 2 is the first factor then.
template <class L>
constexpr Factors factorize_complex(int n)
{
  RadixCounts c(n);
  // Eight lanes: a 4 becomes two 2s if there is a 3 but no 2. One of them makes a radix-6 pass with
  // a 3, the other stays, before the 6: n = 144 is [3, 4, 2, 6] and not [3, 3, 4, 4]. The number
  // of passes is the same, but one fewer is a radix-3 pass with twiddles. With that pass, these
  // lengths are less accurate than with four lanes (docs/accuracy.md).
  const bool split4 = L::lanes == 8 && c.threes && c.fours && !c.twos;
  if (split4) {
    c.fours -= 1;
    c.twos   = 1;  // the one for the 6
  }
  const bool              six     = c.twos && c.threes;
  const bool              eight   = c.twos && c.fours && !six;
  const Factors::Repeated order[] = {
      {2, c.twos - six - eight},
      {5,              c.fives},
      {3,       c.threes - six},
      {4,      c.fours - eight},
      {2,               split4},
      {6,                  six},
      {8,                eight}
  };
  return Factors(n, order);
}

}  // namespace

#endif  // PFFFT_FFT_FACTORS_HPP
