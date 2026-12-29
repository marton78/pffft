// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The real passes of radix 2 and 3, `RealPass<L, 2>` and `RealPass<L, 3>`, and an explanation
of what every real pass computes.

`passes.hpp` calls the function `call()` of these structs. `CplxPass` in `radix.hpp` describes this
function and the other parts of the structs. `radix_real_4.hpp` and `radix_real_5_8_6.hpp` have the
other real passes.

`butterflies.hpp` explains rows, blocks, legs and pairs, the names of the variables, and where the
twiddles of a leg and a pair are in `wa`. `pass_policy.hpp` has the flags, `with_flags()` and
`prefetch()`. The macros compute with whole vectors. `simd/pf_ops.h` defines them. For example,
`SVMADD(f,v,c)` is `c+f*v` and `SVNMADD(f,v,c)` is `c-f*v`, where f is a scalar.
`VCPLXMUL(ar,ai,br,bi)` multiplies the complex number in ar and ai by b and overwrites ar and ai
with the product. `VCPLXMULCONJ` does the same with the conjugate of b.

## What a real pass computes

Each lane has a transform of its own, so what follows holds for each lane. A row of a leg is the
spectrum s of `ido` real values, in FFTPACK order:

    re s(0), re s(1), im s(1), re s(2), im s(2), ...

If `ido` is even, the row ends with s(ido/2), which is real. The complex number s(h) with 0 < h <
ido/2 is the pair of the elements i-1 and i, where i = 2*h.

A forward pass of radix p takes row k of the p legs, that is p short spectra s_0 to s_(p-1). It
combines them into one spectrum f of p*ido real values. This is block k of the output, in FFTPACK
order too. For 0 <= h <= ido/2 and m = 0, 1, ..., p-1:

    z_j = s_j(h) * exp(-2*pi*i * j*h/(p*ido))
    f(h + m*ido) = sum over j of  z_j * exp(-2*pi*i * j*m/p)

The factor in the first line is the conjugate of a twiddle. The second line is the butterfly, a DFT
of p values. The comments in the code call its results f_0 to f_(p-1), so f_m = f(h + m*ido).

The block has only the frequencies up to p*ido/2. Above this, f(g) is the conjugate of f(p*ido - g).
So the butterfly stores f_0, f_1, ... in the rows 0, 2, 4, ..., and the conjugates of f_(p-1),
f_(p-2), ... in the rows 1, 3, .... These are the frequencies h, ido - h, ido + h, 2*ido - h, and so
on. An example for radix 3 with rows of 5 elements:

    row 0    re f(0)  re f(1)  im f(1)  re f(2)  im f(2)
    row 1    re f(3)  im f(3)  re f(4)  im f(4)  re f(5)
    row 2    im f(5)  re f(6)  im f(6)  re f(7)  im f(7)

The butterfly for h = 1 reads the pair of elements 1 and 2 in each leg. It stores f(1), f(4) and
f(6). In the rows 0 and 2, these are the elements 1 and 2 as well. In row 1, they are the mirrored
pair, the elements 2 and 3. The code has three parts:

- **the first elements of the legs**, h = 0. They are real and need no twiddles. The results are
  f(0), which is real, and f(ido), f(2*ido) and so on. The real part of f(ido) is the last element
  of row 1, its imaginary part the first element of row 2.
- **the pairs**, 0 < h < ido/2, with twiddles.
- **the last elements of the legs**, h = ido/2, only if `ido` is even. The comment of the radix-3
  pass below has the formulas.

A backward pass does the reverse: it computes the legs from the blocks. First, the butterfly
computes z_j as the sum over m of f_m * exp(+2*pi*i * j*m/p). Then the pass multiplies z_j by the
twiddle, and not by its conjugate. Neither pass divides by p. So a forward and a backward pass
together multiply the data by p.
*/

#ifndef PFFFT_FFT_PASSES_RADIX_REAL_2_3_HPP
#define PFFFT_FFT_PASSES_RADIX_REAL_2_3_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "pass_policy.hpp"
#include "radix.hpp"

#include <cassert>

namespace {
/**
The real pass of radix 2. Its kernels are `radf2()` and `radb2()`, which use no flags.

The pass exists only in layouts with one lane, and there only for lengths that are 2 times an odd
number. In all other lengths, a 2 that is left beside the 4s becomes a part of a factor 8 or 6
(`factorize_real()` in `factors.hpp`). The 2 is the first factor in the list, so the pass has only
one block. `ido` is odd, so there are no last elements.

@tparam L  the layout
*/
template <class L> struct RealPass<L, 2>
{
  static_assert(L::lanes == 1, "with more lanes, an 8 or a 6 takes the 2");

  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// The kernel for the forward transform.
  /// @param ido     the vectors in a row, an odd number
  /// @param cc, ch  the input and the output, 2*`ido` vectors each
  /// @param wa1     the twiddles of leg 1
  static NEVER_INLINE(void) radf2(int ido, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1)
  {
    // the legs 0 and 1
    const Vec* cc0 = cc;
    const Vec* cc1 = cc + ido;
    // the rows 0 and 1 of the block
    Vec* ch0 = ch;
    Vec* ch1 = ch + ido;

    ch0[0]       = VADD(cc0[0], cc1[0]);
    ch1[ido - 1] = VSUB(cc0[0], cc1[0]);
    for (int i = 2; i < ido; i += 2) {
      // The pairs have z_0 = br + i*bi and z_1 = dr1 + i*di1. Row 0 gets f_0 = z_0 + z_1, and row 1
      // the conjugate of f_1 = z_0 - z_1.
      const int  ic  = ido - i;
      const Vec* x0  = cc0 + i - 1;
      const Vec* x1  = cc1 + i - 1;
      Vec*       y0  = ch0 + i - 1;
      Vec*       y1  = ch1 + ic - 1;
      Reg        dr1 = x1[0], di1 = x1[1];
      const Reg  br = x0[0], bi = x0[1];
      VCPLXMULCONJ(dr1, di1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
      y0[1] = VADD(bi, di1);
      y1[1] = VSUB(di1, bi);
      y0[0] = VADD(br, dr1);
      y1[0] = VSUB(br, dr1);
    }
  }

  /// The kernel for the backward transform.
  /// @param ido     the vectors in a row, an odd number
  /// @param cc, ch  the input and the output, 2*`ido` vectors each
  /// @param wa1     the twiddles of leg 1
  static NEVER_INLINE(void) radb2(int ido, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1)
  {
    // the rows 0 and 1 of the block
    const Vec* cc0 = cc;
    const Vec* cc1 = cc + ido;
    // the legs 0 and 1
    Vec* ch0 = ch;
    Vec* ch1 = ch + ido;

    ch0[0] = VADD(cc0[0], cc1[ido - 1]);
    ch1[0] = VSUB(cc0[0], cc1[ido - 1]);
    for (int i = 2; i < ido; i += 2) {
      // f_0 = a + i*c, and the conjugate of f_1 is b + i*d. Leg 0 gets z_0 = f_0 + f_1. Leg 1 gets
      // z_1 = f_0 - f_1, multiplied by its twiddle.
      const int  ic = ido - i;
      const Vec* x0 = cc0 + i - 1;
      const Vec* x1 = cc1 + ic - 1;
      Vec*       y0 = ch0 + i - 1;
      Vec*       y1 = ch1 + i - 1;
      const Reg  a = x0[0], b = x1[0];
      const Reg  c = x0[1], d = x1[1];
      y0[0]   = VADD(a, b);
      Reg dr1 = VSUB(a, b);
      y0[1]   = VSUB(c, d);
      Reg di1 = VADD(c, d);
      VCPLXMUL(dr1, di1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
      y1[0] = dr1;
      y1[1] = di1;
    }
  }

  /// Runs the pass. The flags have no effect.
  /// @tparam D          forward or backward
  /// @param ido         the vectors in a row, an odd number
  /// @param l1          the number of blocks, always 1
  /// @param cc, ch      the input and the output
  /// @param wa          the twiddles of the pass: `ido` scalars for each leg, from leg 1 on
  template <Direction D>
  static ALWAYS_INLINE(void) call(int /* flags */, int ido, [[maybe_unused]] int l1,
                                  const Vec* RESTRICT cc, Vec* RESTRICT ch, const Scalar* wa)
  {
    assert(l1 == 1 && ido % 2 == 1);
    if constexpr (D == PFFFT_FORWARD) radf2(ido, cc, ch, wa);
    else radb2(ido, cc, ch, wa);
  }
};
}  // namespace

namespace {
/**
The real pass of radix 3. Its kernels are `radf3<F>()` and `radb3<F>()`, where F is 0 or
`PASS_PREFETCH`.

`bodyf()` and `bodyb()` first handle the first elements of all blocks. Then `rowsf()` and `rowsb()`
go through the blocks once more. For each block they handle the pairs and, if `ido` is even, the
last elements. The last pair of a row stands directly before the last element. So right after the
loop over the pairs, the cache still has the lines that the last elements need.

## The last elements of rows with an even `ido`

The passes of radix 3 and 5 are written for an odd and for an even `ido`. `ido` is the product of
the factors that come later in the list. The factors 4 and 2 come before the 3s and 5s
(`factorize_real()` in `factors.hpp`). So `ido` is even only if the list ends with an 8 or a 6.

If `ido` is even, the last element of row k in leg j is a real number n_j = s_j(h) with h = ido/2.
For this h, the factor of n_j in z_j is exp(-pi*i * j/p). This does not depend on the length of the
transform, so the pass needs no twiddles from the table. The outputs X_m = f(ido/2 + m*ido) of the
forward pass are, for an odd p:

    X_m = sum over j of  n_j * exp(-pi*i * j*(2*m+1)/p),    m = 0, 1, ..., (p-1)/2

This is not the usual DFT of real values, where X_0 would be real. Here the frequencies are shifted
by half a step. So X_0 is complex, and the last output, with m = (p-1)/2, is real. The outputs with
a larger m are conjugates of these, and are not stored. The real one is the last element of the
block:

    X_((p-1)/2) = n_0 - n_1 + n_2 - n_3 + ...

The real part of X_m is stored as the last element of row 2*m, and its imaginary part as the first
element of row 2*m+1. For example, with p = 3 and `ido` = 4, the block is

    row 0    re f(0)  re f(1)  im f(1)  re f(2)        X_0 = f(2)
    row 1    im f(2)  re f(3)  im f(3)  re f(4)
    row 2    im f(4)  re f(5)  im f(5)  re f(6)        X_1 = f(6)

The backward pass computes the last elements of the legs from the X_m:

    n_j = 2 * re(sum over m < (p-1)/2 of  X_m * exp(pi*i * j*(2*m+1)/p)) + (-1)^j * X_((p-1)/2)

In radix 4, p is even. The outputs are X_0 and X_1, both are complex, and the backward sum has no
extra term.

@tparam L  the layout
*/
template <class L> struct RealPass<L, 3>
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// The constants of the butterflies: `taur` = cos(2*pi/3), `taui` = sin(2*pi/3) = sqrt(3)/2, and
  /// `taui_2` = 2*`taui` = sqrt(3).
  static constexpr Scalar taur         = Scalar(-0.5);
  static constexpr Scalar taui         = Scalar(0.86602540378443864676);
  static constexpr Scalar minus_taui   = -taui;
  static constexpr Scalar taui_2       = Scalar(1.7320508075688772935);
  static constexpr Scalar minus_taui_2 = -taui_2;

  /// The loops over the blocks and the pairs of the forward pass. With `Even`, also the last
  /// elements.
  /// @tparam F        the flags. Only `PASS_PREFETCH` has an effect.
  /// @tparam Even     whether `ido` is even
  /// @param ido, l1   the vectors in a row, and the number of blocks
  /// @param cc, ch    the input and the output
  /// @param wa1, wa2  the twiddles of the legs 1 and 2
  template <int F, bool Even>
  static ALWAYS_INLINE(void) rowsf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2)
  {
    for (int k = 0; k < l1; k++) {
      // row k of the legs 0, 1 and 2
      const Vec* cc0 = cc + k * ido;
      const Vec* cc1 = cc + (k + l1) * ido;
      const Vec* cc2 = cc + (k + 2 * l1) * ido;
      // the rows 0, 1 and 2 of the block
      Vec* ch0 = ch + 3 * k * ido;
      Vec* ch1 = ch + (3 * k + 1) * ido;
      Vec* ch2 = ch + (3 * k + 2) * ido;
      for (int i = 2; i < ido; i += 2) {
        const int  ic = ido - i;
        const Vec* x0 = cc0 + i - 1;
        const Vec* x1 = cc1 + i - 1;
        const Vec* x2 = cc2 + i - 1;
        Vec*       y0 = ch0 + i - 1;
        Vec*       y1 = ch1 + ic - 1;
        Vec*       y2 = ch2 + i - 1;
        if (F & PASS_PREFETCH) {
          prefetch<L, +1>(ch0 + i - 1, ch2 + i - 1);
          prefetch<L, -1>(ch1 + ic - 1);
        }
        Reg dr1 = x1[0], di1 = x1[1];
        VCPLXMULCONJ(dr1, di1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));

        Reg dr2 = x2[0], di2 = x2[1];
        VCPLXMULCONJ(dr2, di2, LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]));

        // z_0 is the pair of leg 0, and z_j = dr_j + i*di_j. The butterfly computes
        //     f_0      = z_0 + z_1 + z_2
        //     f_1, f_2 = (tr1 +- tr2) + i*(ti1 +- ti2)
        // Row 0 gets f_0, row 2 gets f_1, and row 1 the conjugate of f_2.
        const Reg cr1 = VADD(dr1, dr2);
        const Reg ci1 = VADD(di1, di2);
        y0[0]         = VADD(x0[0], cr1);
        y0[1]         = VADD(x0[1], ci1);
        const Reg tr1 = SVMADD(taur, cr1, x0[0]);
        const Reg ti1 = SVMADD(taur, ci1, x0[1]);
        const Reg tr2 = SVMUL(taui, VSUB(di1, di2));
        const Reg ti2 = SVMUL(taui, VSUB(dr2, dr1));
        y2[0]         = VADD(tr1, tr2);
        y1[0]         = VSUB(tr1, tr2);
        y2[1]         = VADD(ti1, ti2);
        y1[1]         = VSUB(ti2, ti1);
      }
      if constexpr (Even) {
        // The last elements. The formulas in the comment of the struct give
        //     X_0 = n0 + (n1 - n2)/2 - i * sqrt(3)/2 * (n1 + n2)
        //     X_1 = n0 - n1 + n2
        const Reg n0 = cc0[ido - 1];
        const Reg n1 = cc1[ido - 1];
        const Reg n2 = cc2[ido - 1];
        const Reg d  = VSUB(n2, n1);
        ch0[ido - 1] = SVMADD(taur, d, n0);              // re X_0
        ch1[0]       = SVMUL(minus_taui, VADD(n1, n2));  // im X_0
        ch2[ido - 1] = VADD(n0, d);                      // X_1
      }
    }
  }

  /// The loops of the forward pass: the first elements, and then `rowsf()` for the rest.
  /// @tparam F        the flags. Only `PASS_PREFETCH` has an effect.
  /// @param ido, l1   the vectors in a row, and the number of blocks
  /// @param cc, ch    the input and the output
  /// @param wa1, wa2  the twiddles of the legs 1 and 2
  template <int F>
  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2)
  {
    const int leg_size = l1 * ido;
    Vec*      block    = ch;
    for (int k = 0; k < leg_size; k += ido, block += 3 * ido) {
      const Vec* leg0 = cc + k;
      const Reg  x0 = leg0[0], x1 = leg0[leg_size], x2 = leg0[2 * leg_size];
      const Reg  cr1     = VADD(x1, x2);
      block[0]           = VADD(x0, cr1);
      block[2 * ido]     = SVMUL(taui, VSUB(x2, x1));
      block[2 * ido - 1] = SVMADD(taur, cr1, x0);
    }
    if (ido == 1) return;
    if (ido == 3) {
      // One pair in each row: because ido is a constant here, the compiler removes the loop over i.
      // This version never prefetches.
      rowsf<0, false>(3, l1, cc, ch, wa1, wa2);
    } else if (ido & 1) {
      rowsf<F, false>(ido, l1, cc, ch, wa1, wa2);
    } else {
      rowsf<F, true>(ido, l1, cc, ch, wa1, wa2);
    }
  }

  /// The loops over the blocks and the pairs of the backward pass. With `Even`, also the last
  /// elements.
  /// @tparam F        the flags. Only `PASS_PREFETCH` has an effect.
  /// @tparam Even     whether `ido` is even
  /// @param ido, l1   the vectors in a row, and the number of blocks
  /// @param cc, ch    the input and the output
  /// @param wa1, wa2  the twiddles of the legs 1 and 2
  template <int F, bool Even>
  static ALWAYS_INLINE(void) rowsb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2)
  {
    for (int k = 0; k < l1; k++) {
      // the rows 0, 1 and 2 of the block
      const Vec* cc0 = cc + 3 * k * ido;
      const Vec* cc1 = cc + (3 * k + 1) * ido;
      const Vec* cc2 = cc + (3 * k + 2) * ido;
      // row k of the legs 0, 1 and 2
      Vec* ch0 = ch + k * ido;
      Vec* ch1 = ch + (k + l1) * ido;
      Vec* ch2 = ch + (k + 2 * l1) * ido;
      for (int i = 2; i < ido; i += 2) {
        const int  ic = ido - i;
        const Vec* x0 = cc0 + i - 1;
        const Vec* x1 = cc1 + ic - 1;
        const Vec* x2 = cc2 + i - 1;
        Vec*       y0 = ch0 + i - 1;
        Vec*       y1 = ch1 + i - 1;
        Vec*       y2 = ch2 + i - 1;
        if (F & PASS_PREFETCH) prefetch<L, +1>(ch0 + i - 1, ch1 + i - 1, ch2 + i - 1);
        // x0 is f_0, x2 is f_1, and x1 is the conjugate of f_2. The butterfly computes
        //     z_0      = f_0 + f_1 + f_2
        //     z_1, z_2 = (cr1 -+ ci2) + i*(ci1 +- cr2)
        const Reg tr1 = VADD(x2[0], x1[0]);
        const Reg cr1 = SVMADD(taur, tr1, x0[0]);
        y0[0]         = VADD(x0[0], tr1);
        const Reg ti1 = VSUB(x2[1], x1[1]);
        const Reg ci1 = SVMADD(taur, ti1, x0[1]);
        y0[1]         = VADD(x0[1], ti1);
        const Reg cr2 = SVMUL(taui, VSUB(x2[0], x1[0]));
        const Reg ci2 = SVMUL(taui, VADD(x2[1], x1[1]));
        Reg       dr1 = VSUB(cr1, ci2);
        Reg       dr2 = VADD(cr1, ci2);
        Reg       di1 = VADD(ci1, cr2);
        Reg       di2 = VSUB(ci1, cr2);
        VCPLXMUL(dr1, di1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
        y1[0] = dr1;
        y1[1] = di1;
        VCPLXMUL(dr2, di2, LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]));
        y2[0] = dr2;
        y2[1] = di2;
      }
      if constexpr (Even) {
        // The last elements n_j. The block has the real part of X_0 (r), its imaginary part (im)
        // and X_1, which is real (q). The formula in the comment of the struct gives
        //     n_0 = 2*r + q
        //     n_1 =  (r - q) - sqrt(3)*im
        //     n_2 = -(r - q) - sqrt(3)*im
        const Reg r  = cc0[ido - 1];
        const Reg im = cc1[0];
        const Reg q  = cc2[ido - 1];
        const Reg d  = VSUB(r, q);
        const Reg w  = SVMUL(minus_taui_2, im);
        ch0[ido - 1] = VADD(VADD(r, r), q);
        ch1[ido - 1] = VADD(d, w);
        ch2[ido - 1] = VSUB(w, d);
      }
    }
  }

  /// The loops of the backward pass: the first elements, and then `rowsb()` for the rest.
  /// @tparam F        the flags. Only `PASS_PREFETCH` has an effect.
  /// @param ido, l1   the vectors in a row, and the number of blocks
  /// @param cc, ch    the input and the output
  /// @param wa1, wa2  the twiddles of the legs 1 and 2
  template <int F>
  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2)
  {
    const int  leg_size = l1 * ido;
    const Vec* block    = cc;
    for (int k = 0; k < leg_size; k += ido, block += 3 * ido) {
      Vec*      leg0     = ch + k;
      const Reg x0       = block[0];
      const Reg tr1      = VADD(block[2 * ido - 1], block[2 * ido - 1]);
      const Reg cr1      = SVMADD(taur, tr1, x0);
      const Reg ci2      = SVMUL(taui_2, block[2 * ido]);
      leg0[0]            = VADD(x0, tr1);
      leg0[leg_size]     = VSUB(cr1, ci2);
      leg0[2 * leg_size] = VADD(cr1, ci2);
    }
    if (ido == 1) return;
    if (ido == 3) {
      // One pair in each row: because ido is a constant here, the compiler removes the loop over i.
      // This version never prefetches.
      rowsb<0, false>(3, l1, cc, ch, wa1, wa2);
    } else if (ido & 1) {
      rowsb<F, false>(ido, l1, cc, ch, wa1, wa2);
    } else {
      rowsb<F, true>(ido, l1, cc, ch, wa1, wa2);
    }
  }

  /// The kernel for the forward transform.
  /// @tparam F        the flags: 0 or `PASS_PREFETCH`
  /// @param ido, l1   the vectors in a row, and the number of blocks
  /// @param cc, ch    the input and the output
  /// @param wa1, wa2  the twiddles of the legs 1 and 2
  template <int F>
  static NEVER_INLINE(void) radf3(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2)
  {
    bodyf<F>(ido, l1, cc, ch, wa1, wa2);
  }

  /// The kernel for the backward transform.
  /// @tparam F        the flags: 0 or `PASS_PREFETCH`
  /// @param ido, l1   the vectors in a row, and the number of blocks
  /// @param cc, ch    the input and the output
  /// @param wa1, wa2  the twiddles of the legs 1 and 2
  template <int F>
  static NEVER_INLINE(void) radb3(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2)
  {
    bodyb<F>(ido, l1, cc, ch, wa1, wa2);
  }

  /// Runs the pass, with the kernel for its flags.
  /// @tparam D          forward or backward
  /// @param flags       the flags of the pass
  /// @param ido, l1     the vectors in a row, and the number of blocks
  /// @param cc, ch      the input and the output
  /// @param wa          the twiddles of the pass: `ido` scalars for each leg, from leg 1 on
  template <Direction D>
  static ALWAYS_INLINE(void) call(int flags, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa)
  {
    with_flags<L, 0, PASS_PREFETCH>(flags, [&](auto F) ALWAYS_INLINE_LAMBDA {
      if constexpr (D == PFFFT_FORWARD) radf3<F>(ido, l1, cc, ch, wa, wa + ido);
      else radb3<F>(ido, l1, cc, ch, wa, wa + ido);
    });
  }
};
}  // namespace

#endif  // PFFFT_FFT_PASSES_RADIX_REAL_2_3_HPP
