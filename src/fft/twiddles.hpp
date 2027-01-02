// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief Computes the twiddles of a setup.

A twiddle is a complex number of absolute value 1, exp(i*phi), with which a transform multiplies its
values. When a program makes a setup, the constructor of `Setup` (`setup.hpp`) calls
`setup_twiddles()`, the function at the end of this file. It writes two kinds of twiddles into the
memory of the setup:

- the twiddles between the lanes (`lane_twiddles()`). They combine the transforms of the single
  lanes into one spectrum, in the steps before and after the passes.
- the twiddles of the passes (`pass_twiddles()`).

docs/glossary.md explains the terms.

**Roots of unity.** For a transform of length N, all twiddles are roots of unity:

    w(m) = exp(2*pi*i*m/N) = cos(2*pi*m/N) + i*sin(2*pi*m/N),   m = 0 ... N-1

or the conjugates of such numbers. The class `Roots` computes them. It has two aims, accuracy and
speed.

**Accuracy.** The obvious way, to call cos(m*(2*pi/N)), rounds the angle, which can be almost 2*pi.
The error grows with the angle, to several ulps near 2*pi. All transforms with a setup use the same
twiddles, so these errors do not average out: they add up over the passes. In double precision, they
would be most of the error of a transform. So `Roots` first reduces each angle to one of at most
pi/4. This uses integers only and is exact. Then `Roots` computes the cosine and the sine of the
reduced angle in double precision. In this way, 98% of the twiddles in double precision are within
an ulp of the exact value, and all are within 3 ulps. In single precision, the last step rounds the
results to float. They are much more accurate than a float before that, so the twiddles are
practically as accurate as floats can be. docs/accuracy.md ("The twiddles") has the effect on the
transforms.

**Speed.** Most of the time that it takes to make a setup goes into the functions cos() and sin().
But up to eight roots have the same reduced angle. If w(m) = c + i*s has an angle a of at most pi/4,
there are for example

    angle a           c + i*s
    angle pi/2 - a    s + i*c
    angle pi/2 + a   -s + i*c
    angle pi - a     -c + i*s

So `Roots` computes only the angles up to pi/4, stores them in a table, and takes all other roots
from this table.
*/

#ifndef PFFFT_FFT_TWIDDLES_HPP
#define PFFFT_FFT_TWIDDLES_HPP

#include "../pffft_config.h"
#include "factors.hpp"
#include "layout.hpp"
#include "math_constants.hpp"

#include <math.h>
#include <cassert>

namespace {

/// The size of the second table of `Roots`. Only one layout needs the second table (see `Roots`).
/// For the others there is a version of this struct without a member, so that the second table adds
/// nothing to `Roots`.
/// @tparam Table  whether the layout has a second table
template <bool Table> struct EvenRoots
{
  /// The number of roots in the second table: w(0), w(2), w(4) and so on.
  unsigned even_known = 0;
};

template <> struct EvenRoots<false>
{};

/**
The roots of unity w(m) = exp(2*pi*i*m/N) for a transform of length N, and the table that avoids
most calls of cos() and sin().

**The table needs no memory of its own.** The first roots, w(first), w(first + 1) and so on, are
themselves twiddles that the setup needs. The functions below compute these twiddles before the
others, by calls of `add()`. From then on, `get()` finds the other roots in them.

- With several lanes, the table is the twiddles between the lanes with m = 1 (`lane_twiddles()`
  explains m). They are not all next to each other: they are the first two vectors of each block of
  these twiddles (`slot()`). The table starts with w(0). These twiddles are the conjugates of the
  roots, so the table has -sin in place of sin.
- With one lane, the table is the twiddles of leg 1 of the first pass (`pass_twiddles()`). In a
  complex transform it starts with w(0). In a real one it starts with w(1), because the first
  twiddle of a leg, which is 1, is not stored.

**Roots that are not in the table.** `get()` computes such a root.

- With several lanes, the table has at least the roots w(0) to w(N/8 - 1). So only w(N/8) can be
  missing, whose angle is pi/4. (With four lanes, the table has N/8 roots in a real transform and
  N/4 in a complex one.)
- Real transforms with eight lanes are an exception. They have only N/16 twiddles with m = 1, from
  w(0) to w(N/16 - 1), so their table ends at pi/8. But the twiddles with m = 2 are w(0), w(2), w(4)
  and so on, almost up to pi/4. As soon as they are complete, they serve as a second table
  (`even_roots_known()`). Then only w(N/8) and the roots between w(N/16) and w(N/8) with an odd
  number are computed.
- With one lane, the table has only the twiddles of a single leg. Their angles go up to about 2*pi/p
  in a complex transform and pi/p in a real one, where p is the radix of the first pass. This can be
  less than pi/4, for example in a real transform with p = 5. Also, N need not be a multiple of 4.
  Then the reduced angle of a root above pi/2 can lie between the angles of the roots in the table.

@tparam L  the layout
*/
template <class L> class Roots : EvenRoots<(L::lanes == 8 && L::has_real)>
{
public:
  /// Whether the layout has the second table.
  static constexpr bool even_table = L::lanes == 8 && L::has_real;

  /// Makes an empty table.
  /// @param N      the length of the transform
  /// @param first  the number of the first root in the table: 1 in a real transform with one lane,
  ///               else 0
  /// @param table  the memory for the table, which is also the memory of the first twiddles
  Roots(int N, int first, Scalar* table) : N(N), first(first), table(table) {}

  /// Finds or computes the root w(m). The function is fast if the angle is in the same eighth of
  /// the circle as in the call before.
  /// @param m  the number of the root, 0 to N - 1
  /// @param c  gets the real part, cos(2*pi*m/N)
  /// @param s  gets the imaginary part, sin(2*pi*m/N)
  ALWAYS_INLINE(void) get(int m, Scalar* c, Scalar* s)
  {
    assert(0 <= m && m < N);
    // The angle is r/N * pi/2. So r/N, rounded down, is the quarter of the circle. 4 * m cannot
    // overflow, because N <= max_fft_size.
    const int r = 4 * m;
    if (unsigned(r - octant.begin) >= unsigned(octant.size)) octant = octant_of(r);

    // The reduced angle is x/N * pi/2, with x from 0 to N/2. If x is a multiple of 4, it is the
    // angle of the root w(x/4). With several lanes, N is a multiple of 4, and so is x.
    const unsigned x = octant.base + octant.direction * r;
    Scalar         computed[lanes + 1];
    const Scalar*  root = computed;
    // If the table starts with w(1), it does not have w(0). Then x/4 - first is a large unsigned
    // number for w(0), so the test is false, and w(0) is computed.
    if ((lanes != 1 || x % 4 == 0) && x / 4 - first < known) root = slot(x / 4);
    else if constexpr (even_table) {
      // The root is w(x/4). The second table has it if x/4 is an even number 2k: then it is in the
      // two vectors after those of w(k), and k is x/8.
      if (x % 8 == 0 && x / 8 < this->even_known) root = slot(x / 8) + 2 * lanes;
      else compute(x, computed);
    } else compute(x, computed);
    // The cosine is in root[0] and the sine in root[lanes], in the tables and in `computed`.
    *c = octant.re_sign * root[octant.re];
    *s = octant.im_sign * root[octant.im];
  }

  /// Appends the next root to the table. After n calls, the table has w(first) to w(first + n - 1).
  ALWAYS_INLINE(void) add()
  {
    Scalar c, s;
    get(first + known, &c, &s);
    Scalar* root = slot(first + known);
    root[0]      = c;
    root[lanes]  = conjugate ? -s : s;
    ++known;
  }

  /// Switches the second table on, for all later calls of `get()`. The twiddles with m = 2 must be
  /// complete. Only for a layout with `even_table`.
  void even_roots_known() { this->even_known = known; }

  /**
  Finds the place of a root in the table.

  With several lanes, the table is spread over the blocks of the twiddles between the lanes. With
  four lanes, for example, a block is six vectors: the first two belong to the table, and the other
  four are the twiddles with m = 2 and m = 3. So w(0) to w(3) are in the vectors 0 and 1, and w(4)
  to w(7) in the vectors 6 and 7. In vector 6, the scalars 0 to 3 are the real parts of w(4), w(5),
  w(6) and w(7). Vector 7 has the negatives of their imaginary parts. With one lane, the roots are
  pairs of scalars, one after the other.

  @param m  the number of the root
  @returns the address of the real part. The imaginary part is `lanes` scalars after it.
  */
  Scalar* slot(unsigned m) const
  {
    if constexpr (lanes == 1) return table + 2 * (m - first);
    return table + m / lanes * (L::block_twiddles * lanes) + m % lanes;
  }

private:
  /// The number of lanes.
  static constexpr int lanes = L::lanes;

  /// Whether the table has the conjugates of the roots.
  static constexpr bool conjugate = lanes != 1;

  /**
  How the roots in one eighth of the circle follow from the table.

  With r = 4m, the angle of w(m) is r/N * pi/2. The octant has the roots with begin <= r < begin +
  size. Their reduced angle is x/N * pi/2, with x = base + direction * r.
  */
  struct Octant
  {
    /// The range of r.
    int begin, size;

    /// x = base + direction * r. `direction` is +1 or -1.
    int base, direction;

    /// Where the real and the imaginary part of the result are, counted in scalars from the place
    /// of the root in the table: 0 is its cosine, `lanes` its sine.
    int re, im;

    /// The signs with which the two values are multiplied, +1 or -1.
    Scalar re_sign, im_sign;
  };

  /// Finds the octant of an angle.
  /// @param r  the angle in units of pi/2 / N, less than 4N
  /// @returns the octant
  Octant octant_of(int r) const
  {
    const int quarter = r / N;
    // Each quarter of the circle has N values of r. The angles up to pi/4 are its lower octant, the
    // others its upper one. In the upper octant, the reduced angle is the distance to the end of
    // the quarter.
    const int  lower = N / 2 + 1;  // so many r of a quarter are in its lower octant
    const bool upper = r - quarter * N >= lower;
    // The quarters have the numbers 0 to 3. The cosine and the sine change places in an upper
    // octant, and once more in the quarters 1 and 3.
    const bool   exchange = upper != (quarter % 2 != 0);
    const Scalar sine     = conjugate ? -1 : 1;  // the sign of the sines in the table

    Octant o;
    o.begin     = quarter * N + (upper ? lower : 0);
    o.size      = upper ? N - lower : lower;
    o.base      = upper ? (quarter + 1) * N : -quarter * N;
    o.direction = upper ? -1 : 1;
    o.re        = exchange ? lanes : 0;
    o.im        = exchange ? 0 : lanes;
    o.re_sign   = (quarter == 1 || quarter == 2 ? -1 : 1) * (exchange ? sine : 1);
    o.im_sign   = (quarter >= 2 ? -1 : 1) * (exchange ? 1 : sine);
    return o;
  }

  /// Computes a root whose angle is x/N * pi/2. All roots of the table come from this function:
  /// `add()` calls `get()`, which does not find the root in the table yet. For the other twiddles,
  /// `get()` needs this function only a few times. It is not inlined, so `get()` stays short.
  ///
  /// @param x     the angle, 0 to N/2. So it is at most pi/4.
  /// @param root  gets the two values in the form of the table: `root[0]` the cosine, `root[lanes]`
  ///              the sine, with the sign that it has in the table
  NEVER_INLINE(void) compute(int x, Scalar* root) const
  {
    const double angle = (0.5 * M_PI * x) / N;
    const double c = cos(angle), s = sin(angle);
    root[0]     = Scalar(c);
    root[lanes] = Scalar(conjugate ? -s : s);
  }

  /// The length of the transform.
  int N;

  /// The number of the first root in the table.
  unsigned first;

  /// The number of roots in the table.
  unsigned known = 0;

  /// The table.
  Scalar* table;

  /// The octant of the last root that `get()` returned. At first it is empty, so that no angle is
  /// in it.
  Octant octant = {};
};

/**
Computes the twiddles between the lanes, for finalize and preprocess, the steps between the passes
and the spectrum. Each lane has a transform of its own, whose spectrum is f(0), f(1), ... The
twiddle for the number f(k) of the lane m is

    conj(w(m*k)) = exp(-2*pi*i*m*k/N),    m = 1 ... lanes-1,    k = 0 ... Ncvec-1

The numbers of lane 0 need no twiddles. The steps handle `lanes` values of k at a time. So the
memory has one block of 2*(lanes-1) vectors for each `lanes` values of k. The scalars of a vector
there all have the same m, and each has another k. With four lanes, the first two blocks are:

    vector    0        1        2        3        4        5      6        7        ...
              cos      sin      cos      sin      cos      sin    cos      sin
              m = 1    m = 1    m = 2    m = 2    m = 3    m = 3  m = 1    m = 1
              k = 0 to 3                                          k = 4 to 7

cos and sin stand for the real and the imaginary part of the twiddle, so sin is negative for small
angles.

The vectors with m = 1 are the table of `roots` too. So the function computes them first, by calls
of `Roots::add()`.

@tparam L     the layout, with more than one lane
@param roots  the roots of unity. This function writes all twiddles into the memory of their table
              (the argument `table` of the constructor). Before the call, the table must be empty,
              and its first root must be w(0).
@param Ncvec  the number of complex vectors in the array of the transform. It is a multiple of
              `lanes`.
*/
template <class L>
void lane_twiddles(Roots<L>& roots, int Ncvec)
{
  constexpr int lanes = L::lanes;
  for (int k = 0; k < Ncvec; ++k) roots.add();
  for (int m = 2; m < lanes; ++m) {
    for (int k = 0; k < Ncvec; ++k) {
      Scalar *c = roots.slot(k) + 2 * lanes * (m - 1), *s = c + lanes;
      roots.get(m * k, c, s);
      *s = -*s;
    }
    if constexpr (Roots<L>::even_table)
      if (m == 2) roots.even_roots_known();
  }
}

/**
Computes the twiddles of the passes.

The twiddles of the passes follow each other in the order of the factors. For each pass, the legs 1
to ip-1 follow each other. Leg 0 needs no twiddles. The twiddles of leg j are cosines and sines in
turn:

    cos(2*pi * i*j*l1/n), sin(2*pi * i*j*l1/n)

    i = 0 ... ido-1          in a complex transform
    i = 1 ... (ido-1)/2      in a real one

In a pass of radix 8 with twiddles, the 7 twiddles of element i follow each other instead, and then
come those of element i+1. Only the first passes of split complex transforms are such passes
(`Split::split_factors()`). `SplitTop` reads their twiddles as one stream, and not as seven.

The twiddles of a leg take ido * vec_per_elem scalars in the memory. So in a real transform, one
scalar at the end of each leg is not used, or two if `ido` is even.

@tparam L            the layout
@param roots         the roots of unity. With one lane, the table is empty and starts where `wa`
                     starts. With several lanes, it is complete.
@param factors       the factors of n, the length in one lane
@param vec_per_elem  1 for a real transform, 2 for a complex one
@param wa            gets the twiddles: (n-1) * vec_per_elem scalars. (The sum of (ip-1)*ido over
                     all passes is n-1.)
*/
template <class L>
void pass_twiddles(Roots<L>& roots, const Factors& factors, int vec_per_elem, Scalar* wa)
{
  const bool real = vec_per_elem == 1;
  factors.for_each_pass([&](int ip, int l1, int ido) {
    const int first = real ? 1 : 0, pairs = real ? (ido - 1) / 2 : ido;
    if constexpr (L::has_split_radix8) {
      if (ip == 8 && ido > 1) {
        for (int j = 1; j < 8; ++j) {
          for (int i = 0; i < ido; ++i)
            roots.get(i * j * l1 * L::lanes, &wa[14 * i + 2 * j - 2], &wa[14 * i + 2 * j - 1]);
        }
        wa += 14 * ido;
        return;
      }
    }
    for (int j = 1; j < ip; ++j) {
      // The twiddle for i is the root w(i*step), because N = n*lanes.
      const int step = j * l1 * L::lanes;
      for (int i = 0; i < pairs; ++i) {
        // `step` is 1 only in leg 1 of the first pass, and only with one lane. These twiddles are
        // the table of the roots.
        if (step == 1) roots.add();
        else roots.get((first + i) * step, &wa[2 * i], &wa[2 * i + 1]);
      }
      wa += ido * vec_per_elem;
    }
  });
}

/// Computes all twiddles of a transform.
/// @tparam L            the layout
/// @param N             the length of the transform
/// @param factors       the factors of N/lanes
/// @param vec_per_elem  1 for a real transform, 2 for a complex one
/// @param e             gets the twiddles between the lanes. With one lane there are none.
/// @param wa            gets the twiddles of the passes. This memory follows directly after that of
///                      `e`. With one lane, it is the same address as `e`.
template <class L>
void setup_twiddles(int N, const Factors& factors, int vec_per_elem, Scalar* e, Scalar* wa)
{
  const bool real = vec_per_elem == 1;
  Roots<L>   roots(N, L::lanes == 1 && real ? 1 : 0, e);
  if (L::lanes != 1) lane_twiddles(roots, factors.length * vec_per_elem / 2);
  pass_twiddles(roots, factors, vec_per_elem, wa);
}

}  // namespace

#endif  // PFFFT_FFT_TWIDDLES_HPP
