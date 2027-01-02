// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief Divides the length of a transform into factors, and chooses their order.

An FFT whose length is a product of factors is a sequence of passes, one pass for each factor. The
factor is the radix of its pass. When a program makes a setup, `Setup::make_setup()` calls
`factorize_real()` or `factorize_complex()`. The result, a struct `Factors`, is the list from which
the setup makes the plan of the passes (`setup.hpp`) and computes the twiddles (`twiddles.hpp`).
docs/glossary.md explains the terms.

**Which length.** `n` is the length of the transform in one lane, that is, the length N of the whole
transform divided by the number of lanes. It is also the number of elements in an array of the
transform. An element is one vector in a real transform, and two vectors in a complex one.

**The factors.** A valid length has only the prime factors 2, 3 and 5 (`is_valid_size()`). The code
first takes as many factors 4 as possible, so at most one factor 2 is left. Then it combines this 2
with a 3 or a 4 into one factor, 6 or 8, if it can. This saves a pass over the data.

**There is at most one factor 8 or 6, and it is always the last one.** In the last pass of the list,
`ido` is 1, and such a pass needs no twiddles. An 8 at the end takes the place of a 2 and a 4.
Without the 8, the 2 would be the first factor, with the longest rows, and its pass would need
twiddles. More passes of radix 8 would need twiddles, and transforms with them are slower
(docs/tuning.md, "Choices that are the same on all CPUs"). The reason is probably that a butterfly
of radix 8 with twiddles needs about 40 vectors at a time, more than the CPU has registers.

There is one exception. On x86-64, `Split::split_factors()` can put factors 8 in front of the list
of a split complex transform. The passes of these factors go over data that is not in the cache. So
fewer of them save more time than their butterflies cost.

**The order of the passes.** The complex transforms and the backward real transform run the passes
in the order of the list. The forward real transform runs them in the reverse order. `l1` and `ido`
of a pass are the same in all of them.

**The order of the factors decides how the results are rounded.** So a change of the order changes
the last bits of the results.

Some examples:

    n                 real               complex
    40  = 8*5         [5, 8]             [5, 8]
    96  = 2*4*4*3     [4, 4, 6]          [4, 4, 6]
    480 = 2*4*4*3*5   [4, 4, 5, 6]       [5, 4, 4, 6]
                      [4, 3, 5, 8] if the arrays are larger than radix6_max
*/

#ifndef PFFFT_FFT_FACTORS_HPP
#define PFFFT_FFT_FACTORS_HPP

#include "layout.hpp"
#include "sizes.hpp"

#include <cassert>
#include <cstddef>

namespace {

/// The factors of the length of a transform. Each factor is 2, 3, 4, 5, 6 or 8.
struct Factors
{
  /// The number of places in the list. A transform has at most 16 factors: at most one of them is a
  /// 2, and 2 * 3^16 is more than `max_fft_size`. The list has more places than that, because GCC
  /// unrolls the loops over a list of 16 places.
  static constexpr int max_count = 23;
  static_assert(max_fft_size < 2 * 43046721LL,
                "3^16 = 43046721: a transform can have more factors");

  /// The product of the factors, and the number of factors.
  int length, count = 0;

  /// The factors. The first `count` places are used.
  int radix[max_count] = {};  // a constexpr object needs a value in each place

  /// A factor that stands in the list several times, one after the other.
  struct Repeated
  {
    /// The factor, and how often it stands there: 0 times or more.
    int radix, copies;
  };

  /// Makes the list from its parts.
  ///
  /// @tparam Parts  the number of elements of `parts`
  /// @param n       the length. It must be the product of the factors.
  /// @param parts   the factors, in the order of the list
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

  /// Puts a factor 8 in front of the list. The length is 8 times as large then.
  constexpr void prepend_eight()
  {
    assert(count < max_count);
    for (int k = count; k > 0; --k) radix[k] = radix[k - 1];
    radix[0]  = 8;
    count    += 1;
    length   *= 8;
  }

  /**
  Calls a function for each pass, in the order of the factors.

  @tparam Visit  the type of the function
  @param visit   the function. It is called as `visit(ip, l1, ido)`: `ip` is the radix of the pass,
                 `l1` the product of the factors before `ip`, and `ido` the product of the factors
                 after `ip`.

  For example, the factors [4, 3, 8] give the calls (4, 1, 24), (3, 4, 8) and (8, 12, 1).
  */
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

/// The number of factors 4, 2, 3 and 5 of a length.
struct RadixCounts
{
  /// How often the factor is in the length. The 4s are counted first, so `twos` is 0 or 1.
  int fours, twos, threes, fives;

  /// Counts the factors.
  /// @param n  the length. It must have no prime factor above 5.
  constexpr explicit RadixCounts(int n)
  : fours(divide_out(n, 4))
  , twos(divide_out(n, 2))
  , threes(divide_out(n, 3))
  , fives(divide_out(n, 5))
  {
    assert(n == 1);
  }
};

/**
Chooses the factors of a real transform.

The order is: a 2 that is in no 6 or 8, then the 4s, the 3s, the 5s, and a 6 or an 8 at the end. A 2
alone is possible only in a layout with one lane, for example in [2, 3] or [2, 5]. In the other
layouts, a length with a factor 2 always has a factor 4 too. The rows of the 3s and 5s have an even
`ido` if an 8 or a 6 follows, else an odd one.

If the length has a 2 and a 4, the last pass has radix 8 or 6. It has radix 6 if there is a 3 and
the arrays of the transform are small enough. As long as the arrays fit in the cache, 6 is faster,
otherwise 8 is (docs/tuning.md, "Radix 6 as the last pass").

@tparam L          the layout
@param n           the length in one lane
@param radix6_max  the size in bytes of the largest array for which the last pass has radix 6
                   (`pffft_tuning_t`)
@returns the factors
*/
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

/**
Chooses the factors of a complex transform.

The order is: a 2 that is in no 6 or 8, then the 5s, the 3s, the 4s, and a 6 or an 8 at the end. The
last pass has radix 6 if the length has a 2 and a 3, and radix 8 if it has a 2 and a 4 but no 3. A 2
alone is possible only in a layout with one lane, and with eight lanes just before a 6.

@tparam L  the layout
@param n   the length in one lane
@returns the factors
*/
template <class L>
constexpr Factors factorize_complex(int n)
{
  RadixCounts c(n);
  // With eight lanes, a 4 becomes two 2s if there is a 3 but no 2. One of these 2s makes a factor 6
  // with a 3, the other one stays, just before the 6. For example, n = 144 is [3, 4, 2, 6] and not
  // [3, 3, 4, 4]. The number of passes is the same, but one pass of radix 3 with twiddles less.
  // With that pass, these lengths are less accurate than with four lanes (docs/accuracy.md, "Eight
  // lanes").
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
