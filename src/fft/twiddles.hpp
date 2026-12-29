// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The twiddles of a setup: those between the lanes, and those of the passes.
//
// Contract: The functions run when a setup is made. The factors are those of a valid length
// (is_valid_size).

#ifndef PFFFT_FFT_TWIDDLES_HPP
#define PFFFT_FFT_TWIDDLES_HPP

#include "../pffft_config.h"
#include "factors.hpp"
#include "layout.hpp"
#include "math_constants.hpp"

#include <cassert>
#include <cmath>

namespace {

// The size of the second table of Roots, only for the layout that needs one. The other layouts have
// an empty struct, so their machine code stays the same.
template <bool Table> struct EvenRoots
{
  unsigned even_known = 0;
};

template <> struct EvenRoots<false>
{};

// The roots of unity w(m) = exp(2*pi*i*m/N), 0 <= m < N, for a transform of length N.
//
// A setup spends most of its time in cos() and sin(). So the angles up to pi/4 are computed once.
// All other roots have the same values, exchanged or with other signs.
//
// The first roots are themselves twiddles of the setup: w(first), w(first + 1) and so on. They are
// the table for the others, so the table needs no memory of its own:
//   - With several lanes, the lane twiddles of m = 1 are the table (lane_twiddles). It starts with
//     w(0), and has the conjugates of the roots.
//   - With one lane, the first leg of the first pass is the table (pass_twiddles).
// A root that the table lacks is computed. With several lanes, only the one at pi/4 can be missing.
// Real transforms with eight lanes are an exception: their table ends at pi/8. But the lane
// twiddles of m = 2 are the roots with an even number up to pi/4. As soon as they are complete,
// they are a second table (even_roots_known). With one lane, the table can end below pi/4, or N is
// no multiple of 4 and the angles in the other quarters are not those of the first one.
//
// Each angle is reduced exactly, with integers, to one of at most pi/4. Then the reduced angle is
// evaluated in double precision. So in double precision, 98% of the twiddles are within an ulp, and
// all within 3 ulps. In single precision, they are as good as rounded.
//
// The shorter form cos(m*(2*pi/N)) rounds angles of up to 2*pi. The error grows with the angle, to
// several ulps near 2*pi. Every transform of a setup uses the same twiddles, so these errors do not
// average out: they add up over the passes. They would be most of the error of the f64 transforms
// (docs/accuracy.md).
template <class L> class Roots : EvenRoots<(L::lanes == 8 && L::has_real)>
{
public:
  static constexpr bool even_table = L::lanes == 8 && L::has_real;

  // The table starts with w(first). It is empty at first.
  Roots(int N, int first, Scalar* table) : N(N), first(first), table(table) {}

  // *c and *s are the real and the imaginary part of w(m). This is fast if m is in the same octant
  // as in the call before.
  ALWAYS_INLINE(void) get(int m, Scalar* c, Scalar* s)
  {
    assert(0 <= m && m < N);
    const int r = 4 * m;  // The angle is r/N * pi/2. No overflow: N <= max_fft_size.
    if (unsigned(r - octant.begin) >= unsigned(octant.size)) octant = octant_of(r);

    // the angle in the first octant, x/N * pi/2. With several lanes, N and x are multiples of 4.
    const unsigned x = octant.base + octant.direction * r;
    Scalar         computed[lanes + 1];
    const Scalar*  root = computed;
    // If x/4 < first, the unsigned difference is large. So this root is computed too.
    if ((lanes != 1 || x % 4 == 0) && x / 4 - first < known) root = slot(x / 4);
    else if constexpr (even_table) {
      // w(2k) is next to w(k)
      if (x % 8 == 0 && x / 8 < this->even_known) root = slot(x / 8) + 2 * lanes;
      else compute(x, computed);
    } else compute(x, computed);
    *c = octant.re_sign * root[octant.re];
    *s = octant.im_sign * root[octant.im];
  }

  // Stores the next root in the table.
  ALWAYS_INLINE(void) add()
  {
    Scalar c, s;
    get(first + known, &c, &s);
    Scalar* root = slot(first + known);
    root[0]      = c;
    root[lanes]  = conjugate ? -s : s;
    ++known;
  }

  // The lane twiddles of m = 2 are complete.
  void even_roots_known() { this->even_known = known; }

  // where the table has w(m): the real part, and `lanes` scalars after it the imaginary part
  Scalar* slot(unsigned m) const
  {
    if constexpr (lanes == 1) return table + 2 * (m - first);
    return table + m / lanes * (L::block_twiddles * lanes) + m % lanes;
  }

private:
  static constexpr int  lanes     = L::lanes;
  static constexpr bool conjugate = lanes != 1;

  // The angles r/N * pi/2 with begin <= r < begin + size, an eighth of the circle. Their roots have
  // the values of the angles x/N * pi/2 in the first octant, with x = base + direction * r.
  struct Octant
  {
    int    begin, size;
    int    base, direction;
    int    re, im;  // where the two values are, counted from the slot of the table
    Scalar re_sign, im_sign;
  };

  Octant octant_of(int r) const
  {
    const int    quarter  = r / N;
    const int    lower    = N / 2 + 1;  // so many r of a quarter are in its lower octant
    const bool   upper    = r - quarter * N >= lower;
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

  // The root with the angle x/N * pi/2, at most pi/4, as a slot of the table has it. Most calls of
  // get() do not need this function. It is not inlined, so get() stays short.
  NEVER_INLINE(void) compute(int x, Scalar* root) const
  {
    const double angle = (0.5 * M_PI * x) / N;
    const double c = cos(angle), s = sin(angle);
    root[0]     = Scalar(c);
    root[lanes] = Scalar(conjugate ? -s : s);
  }

  int      N;
  unsigned first;
  unsigned known = 0;  // so many roots are in the table
  Scalar*  table;
  Octant   octant = {};  // that of the last root. At first an empty one.
};

// The twiddles that combine the lanes of a transform of length N, for the
// reordering (finalize and preprocess): for k = 0 .. Ncvec-1 and
// m = 1 .. lanes-1 the pair
//   cos, sin of -2*pi*m*k/N.
// The memory has a block of 2*(lanes-1) vectors for every `lanes` values of k: the
// cosines of m = 1, one k per lane, then the sines of m = 1, the cosines of
// m = 2 and so on. Ncvec is a multiple of lanes.
//
// The table of the roots is the same memory, and has those of m = 1.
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

// The twiddles of the passes: pass after pass in the order of the factors, and for each pass the
// legs j = 1 .. ip-1. The pairs of a leg are cos, sin of 2*pi*i*j*l1/n with i = 0 .. ido-1 in a
// complex transform, and i = 1 .. (ido-1)/2 in a real one. A leg takes ido elements of vec_per_elem
// scalars. So a real leg has one scalar at its end that is not used, or two if ido is even.
//
// wa has room for (n-1)*vec_per_elem scalars: the sum of (ip-1)*ido over the passes is n-1.
template <class L>
void pass_twiddles(Roots<L>& roots, const Factors& factors, int vec_per_elem, Scalar* wa)
{
  const bool real = vec_per_elem == 1;
  factors.for_each_pass([&](int ip, int l1, int ido) {
    const int first = real ? 1 : 0, pairs = real ? (ido - 1) / 2 : ido;
    for (int j = 1; j < ip; ++j) {
      const int step = j * l1 * L::lanes;  // the angle of i is that of w(i*step): N = n*lanes
      for (int i = 0; i < pairs; ++i) {
        if (step == 1) roots.add();  // one lane, the first leg: the table is here
        else roots.get((first + i) * step, &wa[2 * i], &wa[2 * i + 1]);
      }
      wa += ido * vec_per_elem;
    }
  });
}

// All twiddles of a transform of length N: those between the lanes to e (none with one lane), those
// of the passes to wa, which follows them in memory.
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
