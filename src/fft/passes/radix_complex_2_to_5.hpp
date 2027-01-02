// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The complex passes of radix 2, 3, 4 and 5: `CplxPass<L, 2>` to `CplxPass<L, 5>`.

These are the complex passes that multiply by twiddles. `radix_complex_8_6.hpp` has the passes
without twiddles. The comment of `CplxPass` in `radix.hpp` describes the functions `call()`,
`body()` and `bfly()` and the kernels of all these structs. `butterflies.hpp` explains rows, blocks
and legs and the names of the variables, and `pass_policy.hpp` the flags. The drivers in
`passes.hpp` call `call()`. `split_top.hpp` calls the butterflies of radix 3, 4 and 5.

`butterflies.hpp` also says where the twiddles of a leg and an element are in `wa`, and it has
`keep_pointers()`, `add_signed()`, `sub_signed()` and the functions `wide_...()`. `pass_policy.hpp`
has `with_flags()`, `prefetch()` and `prefetch_rows()`. The macros compute with whole vectors.
`simd/pf_ops.h` defines them. For example, `SVMADD(f,v,c)` is `c+f*v` and `SVNMADD(f,v,c)` is
`c-f*v`, where f is a scalar. `VCPLXMUL(ar,ai,br,bi)` multiplies the complex number in ar and ai by
b and overwrites ar and ai with the product. `VCPLXMULCONJ` does the same with the conjugate of b.

## What a pass computes

A complex pass reads blocks and writes legs, in both directions. A butterfly takes one complex
element from each row of a block, x_0 to x_(p-1), and computes one element for each leg:

    y_j = w_j * (sum over m of x_m * exp(sign * 2*pi*i * j*m/p)),    j = 0, 1, ..., p-1

`sign` is -1 in the forward transform and +1 in the backward one. w_j is the twiddle of leg j in the
backward transform, and its conjugate in the forward one. w_0 is 1.

## The kernels

    radix    kernels                        flags that they use
    2        passf2                         none
    3        passf3<F>                      PASS_PREFETCH
    4        passf4<F>                      all flags but those for other radices
             passb4_interleaved             the same, but not PASS_TWO_ROWS
    5        passf5                         none

## The last pass

In the last pass of a transform, each row has only one element. `ido` counts vectors here, so it is
2. All twiddles of this pass are 1. Radix 4 has loops without twiddles for this case. In radix 3 and
5 the case is rare, and has no loops of its own: these are last passes only with one lane, at
lengths without a factor 4 (`factorize_complex()` in `factors.hpp`). They multiply by the twiddle 1,
which `pass_twiddles()` (`twiddles.hpp`) stores as 1 and 0.

## The constants

The constants of the butterflies, such as sin(2*pi/3), are written with the digits of a double and
without the suffix `f`, because `Scalar` can be double. If `Scalar` is float, they are rounded to
the same values as literals with the suffix.
*/

#ifndef PFFFT_FFT_PASSES_RADIX_COMPLEX_2_TO_5_HPP
#define PFFFT_FFT_PASSES_RADIX_COMPLEX_2_TO_5_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "butterflies.hpp"
#include "pass_policy.hpp"
#include "radix.hpp"

#include <cassert>

namespace {
/**
The complex pass of radix 2. It has one kernel, `passf2()`, which uses no flags.

The butterfly is y0 = x0 + x1 and y1 = (x0 - x1) * w1. The sign of the transform only changes the
twiddle. So the loop is the same for both directions, and `sign` is a variable in it.

Transforms with four lanes have no such pass (`CplxPassRadices`).

@tparam L  the layout
*/
template <class L> struct CplxPass<L, 2>
{
  static_assert(L::lanes != 4, "with four lanes, an 8 or a 6 takes the 2");

  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// The kernel for both directions.
  /// @param ido, l1  the vectors in a row, and the number of blocks
  /// @param cc, ch   the input and the output
  /// @param wa1      the twiddles of leg 1
  /// @param sign     the sign of the transform
  static NEVER_INLINE(void) passf2(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, Scalar sign)
  {
    const int leg_size = l1 * ido;
    if (ido <= 2) {
      // the last pass: no twiddles
      for (int k = 0; k < leg_size; k += ido, ch += ido, cc += 2 * ido) {
        const Vec* cc1 = cc + ido;
        Vec*       ch1 = ch + leg_size;
        ch[0]          = VADD(cc[0], cc1[0]);
        ch1[0]         = VSUB(cc[0], cc1[0]);
        ch[1]          = VADD(cc[1], cc1[1]);
        ch1[1]         = VSUB(cc[1], cc1[1]);
      }
    } else {
      for (int k = 0; k < leg_size; k += ido, ch += ido, cc += 2 * ido) {
        const Vec* cc1 = cc + ido;
        Vec*       ch1 = ch + leg_size;
        for (int i = 0; i < ido - 1; i += 2) {
          Reg       dr1 = VSUB(cc[i], cc1[i]);
          Reg       di1 = VSUB(cc[i + 1], cc1[i + 1]);
          const Reg wr  = LD_PS1(wa1[i]);
          const Reg wi  = VMUL(LD_PS1(sign), LD_PS1(wa1[i + 1]));
          ch[i]         = VADD(cc[i], cc1[i]);
          ch[i + 1]     = VADD(cc[i + 1], cc1[i + 1]);
          VCPLXMUL(dr1, di1, wr, wi);
          ch1[i]     = dr1;
          ch1[i + 1] = di1;
        }
      }
    }
  }

  /// Runs the pass. The flags have no effect.
  /// @param ido, l1    the vectors in a row, and the number of blocks
  /// @param cc, ch     the input and the output
  /// @param wa         the twiddles of the pass: `ido` scalars for each leg, from leg 1 on
  /// @param sign       the sign of the transform, from `sign_of()`
  static ALWAYS_INLINE(void) call(int /* flags */, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa, int sign)
  {
    passf2(ido, l1, cc, ch, wa, sign);
  }
};
}  // namespace

namespace {
/// The complex pass of radix 3. Its kernels are `passf3<0>()` and, with prefetches,
/// `passf3<PASS_PREFETCH>()`.
/// @tparam L  the layout
template <class L> struct CplxPass<L, 3>
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /**
  The butterfly for one element, with its twiddles. `body()` calls it, and also `SplitTop::bfly3()`
  (`split_top.hpp`), whose inputs are in a local array. So the distances of the inputs and of the
  outputs are arguments.

  @tparam D          the direction of the transform
  @param c           the input of row 0: the real parts at `c[0]`, the imaginary parts at `c[1]`.
                     Those of row j are at `c[j*s]` and `c[j*s+1]`.
  @param s           the distance of the inputs, in vectors
  @param w1, w2      the twiddles of the legs 1 and 2 for this element, two scalars each
  @param d           the output for leg 0, in the same form. The output for leg j is at `d[j*ds]`
                     and `d[j*ds+1]`.
  @param ds          the distance of the outputs, in vectors

  The pointers `c` and `d` are not `RESTRICT`, for the reason that `CplxPass<L, 5>::bfly()` gives.
  */
  template <Direction D>
  static ALWAYS_INLINE(void) bfly(const Vec* c, int s, const Scalar* w1, const Scalar* w2, Vec* d,
                                  int ds)
  {
    // The outputs 1 and 2, before the twiddles, are (cr1 -+ ci2) + i*(ci1 +- cr2). The sign of the
    // transform is in taui.
    constexpr int       sign = sign_of(D);
    static const Scalar taur = Scalar(-0.5);                           // cos(2*pi/3)
    const Scalar        taui = Scalar(0.86602540378443864676) * sign;  // sin(2*pi/3) = sqrt(3)/2
    const Reg           tr1  = VADD(c[s], c[2 * s]);
    const Reg           cr1  = SVMADD(taur, tr1, c[0]);
    d[0]                     = VADD(c[0], tr1);
    const Reg ti1            = VADD(c[s + 1], c[2 * s + 1]);
    const Reg ci1            = SVMADD(taur, ti1, c[1]);
    d[1]                     = VADD(c[1], ti1);
    const Reg    cr2         = SVMUL(taui, VSUB(c[s], c[2 * s]));
    const Reg    ci2         = SVMUL(taui, VSUB(c[s + 1], c[2 * s + 1]));
    Reg          dr1         = VSUB(cr1, ci2);
    Reg          dr2         = VADD(cr1, ci2);
    Reg          di1         = VADD(ci1, cr2);
    Reg          di2         = VSUB(ci1, cr2);
    const Scalar wr1 = w1[0], wi1 = sign * w1[1];
    const Scalar wr2 = w2[0], wi2 = sign * w2[1];
    VCPLXMUL(dr1, di1, LD_PS1(wr1), LD_PS1(wi1));
    d[ds]     = dr1;
    d[ds + 1] = di1;
    VCPLXMUL(dr2, di2, LD_PS1(wr2), LD_PS1(wi2));
    d[2 * ds]     = dr2;
    d[2 * ds + 1] = di2;
  }

  /// The loops over the blocks and the elements.
  /// @tparam F          the flags. Only `PASS_PREFETCH` has an effect.
  /// @tparam D          the direction of the transform
  /// @param ido, l1     the vectors in a row, and the number of blocks
  /// @param cc, ch      the input and the output
  /// @param wa1, wa2    the twiddles of the legs 1 and 2
  template <int F, Direction D>
  static ALWAYS_INLINE(void) body(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2)
  {
    const int leg_size = l1 * ido;
    assert(ido >= 2);
    for (int k = 0; k < leg_size; k += ido, cc += 3 * ido, ch += ido) {
      for (int i = 0; i < ido - 1; i += 2) {
        if (F & PASS_PREFETCH) prefetch_rows<L, 3>(ch + i, leg_size);
        bfly<D>(cc + i, ido, wa1 + i, wa2 + i, ch + i, leg_size);
      }
    }
  }

  /// The kernel for both directions.
  /// @tparam F        the flags: 0 or `PASS_PREFETCH`
  /// @param ido, l1   the vectors in a row, and the number of blocks
  /// @param cc, ch    the input and the output
  /// @param wa1, wa2  the twiddles of the legs 1 and 2
  /// @param sign      the sign of the transform
  template <int F>
  static NEVER_INLINE(void) passf3(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, Scalar sign)
  {
    if (sign < 0) {
      body<F, PFFFT_FORWARD>(ido, l1, cc, ch, wa1, wa2);
    } else {
      body<F, PFFFT_BACKWARD>(ido, l1, cc, ch, wa1, wa2);
    }
  }

  /// Runs the pass, with the kernel for its flags.
  /// @param flags      the flags of the pass
  /// @param ido, l1    the vectors in a row, and the number of blocks
  /// @param cc, ch     the input and the output
  /// @param wa         the twiddles of the pass: `ido` scalars for each leg, from leg 1 on
  /// @param sign       the sign of the transform, from `sign_of()`
  static ALWAYS_INLINE(void) call(int flags, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa, int sign)
  {
    with_flags<L, 0, PASS_PREFETCH>(flags, [&](auto F) ALWAYS_INLINE_LAMBDA {
      passf3<F>(ido, l1, cc, ch, wa, wa + ido, sign);
    });
  }
};
}  // namespace

namespace {
/**
The complex pass of radix 4. It has several kernels, which all give the same bits. They differ in
the way in which they use the registers and the memory:

    flags F of passf4<F>      loops      what is special
    0                         steps()    one vector per register, one element at a time
    PASS_WHOLE_LINES          steps()    two elements at a time, so that the stores fill whole
                                         64-byte lines (only if a vector has 16 bytes)
    PASS_TWO_ROWS             rows2()    a 256-bit register holds a vector of each of two blocks
    PASS_RE_IM_4              ri2()      a 256-bit register holds one element, [re | im] (only in
                                         the last pass)
    PASS_RE_IM_4 | PASS_WHOLE_LINES
                              ri2()      the same, two elements at a time

Each of them also exists with `PASS_PREFETCH`, but those for whole lines only in some builds
(`with_line_flags()`). The layout decides which of these kernels are compiled: those with 256-bit
registers need `L::has_wide` or `L::has_wide_rows`, those for whole lines `L::whole_lines`, and the
prefetches `L::prefetch`. The function `call()` chooses the kernel of a pass.
`passb4_interleaved()` is the kernel for a last pass whose output is interleaved.

@tparam L  the layout
*/
template <class L> struct CplxPass<L, 4>
{
  using Ops     = Ops_t<L>;
  using Vec     = Vec_t<L>;
  using Reg     = Reg_t<L>;
  using Scalar  = Scalar_t<L>;
  using Wide    = Wide_t<L>;
  using WideVec = WideVec_t<L>;

  /// The flag `PASS_WHOLE_LINES` if the pass has kernels for it, else 0. These kernels write two
  /// elements to each output stream at a time, which are four vectors of 16 bytes. If a vector has
  /// 32 bytes, a single element fills a line. So there, the other kernels store whole lines too.
  static constexpr int lines = sizeof(Vec) == 16 ? PASS_WHOLE_LINES : 0;

  /**
  The butterfly for one element, with its twiddles. `steps()` calls it, and also `SplitTop::bfly4()`
  (`split_top.hpp`).

  @tparam D          the direction of the transform
  @param c           the input of row 0: the real parts at `c[0]`, the imaginary parts at `c[1]`.
                     Those of row j are at `c[j*s]` and `c[j*s+1]`.
  @param s           the distance of the inputs, in vectors
  @param w1, w2, w3  the twiddles of the legs 1 to 3 for this element, two scalars each
  @param d           the output for leg 0, in the same form. The output for leg j is at `d[j*ds]`
                     and `d[j*ds+1]`. This is in the output of the pass, or in a local array if the
                     kernel stores whole lines.
  @param ds          the distance of the outputs, in vectors

  The function stores each output as soon as it is computed.
  */
  template <Direction D>
  static ALWAYS_INLINE(void) bfly(const Vec* RESTRICT c, int s, const Scalar* w1, const Scalar* w2,
                                  const Scalar* w3, Vec* RESTRICT d, int ds)
  {
    const Reg tr1 = VSUB(c[0], c[2 * s + 0]);
    const Reg tr2 = VADD(c[0], c[2 * s + 0]);
    const Reg ti1 = VSUB(c[1], c[2 * s + 1]);
    const Reg ti2 = VADD(c[1], c[2 * s + 1]);
    // With t_n = tr_n + i*ti_n, and x_j for the input of row j:
    //     t_1 = x_0 - x_2,  t_2 = x_0 + x_2,  t_3 = x_1 + x_3,  t_4 = i * (x_1 - x_3)
    //     outputs 0 and 2: t_2 +- t_3,   outputs 1 and 3: t_1 +- sign*t_4
    // add_signed() and sub_signed() apply the sign.
    const Reg tr4 = VSUB(c[3 * s + 1], c[1 * s + 1]);
    const Reg ti4 = VSUB(c[1 * s + 0], c[3 * s + 0]);
    const Reg tr3 = VADD(c[s + 0], c[3 * s + 0]);
    const Reg ti3 = VADD(c[s + 1], c[3 * s + 1]);

    d[0]    = VADD(tr2, tr3);
    Reg cr2 = VSUB(tr2, tr3);
    d[1]    = VADD(ti2, ti3);
    Reg ci2 = VSUB(ti2, ti3);

    Reg           cr1  = add_signed<L, D>(tr1, tr4);
    Reg           cr3  = sub_signed<L, D>(tr1, tr4);
    Reg           ci1  = add_signed<L, D>(ti1, ti4);
    Reg           ci3  = sub_signed<L, D>(ti1, ti4);
    constexpr int sign = sign_of(D);
    const Scalar  wr1  = w1[0];
    const Scalar  wi1  = sign * w1[1];
    VCPLXMUL(cr1, ci1, LD_PS1(wr1), LD_PS1(wi1));
    const Scalar wr2 = w2[0];
    const Scalar wi2 = sign * w2[1];
    d[ds]            = cr1;
    d[ds + 1]        = ci1;

    VCPLXMUL(cr2, ci2, LD_PS1(wr2), LD_PS1(wi2));
    const Scalar wr3 = w3[0];
    const Scalar wi3 = sign * w3[1];
    d[2 * ds]        = cr2;
    d[2 * ds + 1]    = ci2;

    VCPLXMUL(cr3, ci3, LD_PS1(wr3), LD_PS1(wi3));
    d[3 * ds]     = cr3;
    d[3 * ds + 1] = ci3;
  }

  /// The butterfly for one element of the last pass, where `ido` is 2 and all twiddles are 1.
  /// @tparam D          the direction of the transform
  /// @param c           the block: four rows of one element each
  /// @param d           the output for leg 0. The output for leg j is at `d[j*ds]` and `d[j*ds+1]`.
  /// @param ds          the distance of the outputs, in vectors
  template <Direction D>
  static ALWAYS_INLINE(void) bfly2(const Vec* RESTRICT c, Vec* RESTRICT d, int ds)
  {
    constexpr int ido = 2;
    const Reg     tr1 = VSUB(c[0], c[2 * ido + 0]);
    const Reg     tr2 = VADD(c[0], c[2 * ido + 0]);
    const Reg     ti1 = VSUB(c[1], c[2 * ido + 1]);
    const Reg     ti2 = VADD(c[1], c[2 * ido + 1]);
    // tr4 + i*ti4 = i * (x1 - x3), as in bfly()
    const Reg ti4 = VSUB(c[1 * ido + 0], c[3 * ido + 0]);
    const Reg tr4 = VSUB(c[3 * ido + 1], c[1 * ido + 1]);
    const Reg tr3 = VADD(c[ido + 0], c[3 * ido + 0]);
    const Reg ti3 = VADD(c[ido + 1], c[3 * ido + 1]);

    d[0]          = VADD(tr2, tr3);
    d[1]          = VADD(ti2, ti3);
    d[ds]         = add_signed<L, D>(tr1, tr4);
    d[ds + 1]     = add_signed<L, D>(ti1, ti4);
    d[2 * ds]     = VSUB(tr2, tr3);
    d[2 * ds + 1] = VSUB(ti2, ti3);
    d[3 * ds]     = sub_signed<L, D>(tr1, tr4);
    d[3 * ds + 1] = sub_signed<L, D>(ti1, ti4);
  }

  /**
  The loops with one vector per register.

  With E = 2, each step of the loop computes two elements before it stores them. Each of the four
  output streams then gets four vectors one directly after the other. These are 64 bytes, a whole
  line, if a vector has 16 bytes. The two elements are neighbours in a row. In the last pass a row
  has only one element, so there they come from two neighbouring blocks.

  @tparam F             the flags. Only `PASS_PREFETCH` has an effect here.
  @tparam D             the direction of the transform
  @tparam E             the elements in a step, 1 or 2. For 2, a row must have an even number of
                        elements, or if `ido` is 2, `l1` must be even.
  @param ido, l1        the vectors in a row, and the number of blocks
  @param cc, ch         the input and the output
  @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  */
  template <int F, Direction D, int E>
  static ALWAYS_INLINE(void) steps(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3)
  {
    const int leg_size = l1 * ido;
    if (ido == 2) {
      for (int k = 0; k < leg_size; k += E * ido, ch += E * ido, cc += 4 * E * ido) {
        if (F & PASS_PREFETCH) prefetch_rows<L, 4>(ch, leg_size);
        if constexpr (E == 1) {
          bfly2<D>(cc, ch, leg_size);
        } else {
          Reg o[8], q[8];  // the outputs of the two elements
          bfly2<D>(cc, o, 2);
          bfly2<D>(cc + 4 * ido, q, 2);
          for (int j = 0; j < 4; ++j) {
            ch[j * leg_size]     = o[2 * j];
            ch[j * leg_size + 1] = o[2 * j + 1];
            ch[j * leg_size + 2] = q[2 * j];
            ch[j * leg_size + 3] = q[2 * j + 1];
          }
        }
      }
      return;
    }
    for (int k = 0; k < leg_size; k += ido, ch += ido, cc += 4 * ido) {
      for (int i = 0; i < ido - 1; i += 2 * E) {
        const Vec* x = cc + i;
        Vec*       y = ch + i;
        if (F & PASS_PREFETCH) prefetch_rows<L, 4>(y, leg_size);
        if constexpr (E == 1) {
          bfly<D>(x, ido, wa1 + i, wa2 + i, wa3 + i, y, leg_size);
        } else {
          Reg o[8], q[8];  // the outputs of the two elements
          bfly<D>(x, ido, wa1 + i, wa2 + i, wa3 + i, o, 2);
          bfly<D>(x + 2, ido, wa1 + i + 2, wa2 + i + 2, wa3 + i + 2, q, 2);
          for (int j = 0; j < 4; ++j) {
            y[j * leg_size]     = o[2 * j];
            y[j * leg_size + 1] = o[2 * j + 1];
            y[j * leg_size + 2] = q[2 * j];
            y[j * leg_size + 3] = q[2 * j + 1];
          }
        }
      }
    }
  }

  /**
  The loops with two rows per register, for passes with twiddles (`ido` > 2) and an even number of
  blocks. `butterflies.hpp` explains this use of the 256-bit registers.

  Each step of the outer loop does the blocks k and k+1. They are 8 rows of the input, which follow
  each other in memory. Row j of block k and row j of block k+1 go into the same registers. In the
  output, the results of the two blocks are neighbouring rows of each leg.

  These are 16 streams. The inner loop advances only 7 pointers, so that no address has to be loaded
  from the stack again. The other addresses are at fixed distances from these:

      x0          row 0 of the 8 rows. The rows 1, 2 and 4 are ido, 2*ido and 4*ido vectors later.
      x3          row 3. The rows 5 and 7 are 2*ido and 4*ido vectors later.
      x6          row 6
      y0 to y3    row k of the legs 0 to 3. Row k+1 of each leg is ido vectors later.

  @tparam F             the flags. Only `PASS_PREFETCH` has an effect here.
  @tparam D             the direction of the transform
  @param ido, l1        the vectors in a row, and the number of blocks
  @param cc, ch         the input and the output
  @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  */
  template <int F, Direction D>
  static ALWAYS_INLINE(void) rows2(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += 2 * ido, ch += 2 * ido, cc += 8 * ido) {
      const Vec* x0 = cc;
      const Vec* x3 = cc + 3 * ido;
      const Vec* x6 = cc + 6 * ido;
      Vec*       y0 = ch;
      Vec*       y1 = ch + leg_size;
      Vec*       y2 = ch + 2 * leg_size;
      Vec*       y3 = ch + 3 * leg_size;
      for (int i  = 0; i < ido - 1;
           i += 2, x0 += 2, x3 += 2, x6 += 2, y0 += 2, y1 += 2, y2 += 2, y3 += 2)
      {
        if (F & PASS_PREFETCH)
          prefetch<L, +1>(y0, y0 + ido, y1, y1 + ido, y2, y2 + ido, y3, y3 + ido);
        const WideVec x0r = Wide::load2(x0, x0 + 4 * ido);
        const WideVec x0i = Wide::load2(x0 + 1, x0 + 4 * ido + 1);
        const WideVec x1r = Wide::load2(x0 + ido, x3 + 2 * ido);
        const WideVec x1i = Wide::load2(x0 + ido + 1, x3 + 2 * ido + 1);
        const WideVec x2r = Wide::load2(x0 + 2 * ido, x6);
        const WideVec x2i = Wide::load2(x0 + 2 * ido + 1, x6 + 1);
        const WideVec x3r = Wide::load2(x3, x3 + 4 * ido);
        const WideVec x3i = Wide::load2(x3 + 1, x3 + 4 * ido + 1);
        // From here on, the operations are those of bfly().
        const WideVec tr1 = Wide::sub(x0r, x2r);
        const WideVec tr2 = Wide::add(x0r, x2r);
        const WideVec ti1 = Wide::sub(x0i, x2i);
        const WideVec ti2 = Wide::add(x0i, x2i);
        const WideVec tr4 = Wide::sub(x3i, x1i);
        const WideVec ti4 = Wide::sub(x1r, x3r);
        const WideVec tr3 = Wide::add(x1r, x3r);
        const WideVec ti3 = Wide::add(x1i, x3i);
        Wide::store2(y0, y0 + ido, Wide::add(tr2, tr3));
        Wide::store2(y0 + 1, y0 + ido + 1, Wide::add(ti2, ti3));
        WideVec cr2 = Wide::sub(tr2, tr3);
        WideVec ci2 = Wide::sub(ti2, ti3);
        WideVec cr1 = wide_add_signed<L, D>(tr1, tr4);
        WideVec cr3 = wide_sub_signed<L, D>(tr1, tr4);
        WideVec ci1 = wide_add_signed<L, D>(ti1, ti4);
        WideVec ci3 = wide_sub_signed<L, D>(ti1, ti4);
        wide_cplxmul<L, D>(cr1, ci1, wa1 + i);
        Wide::store2(y1, y1 + ido, cr1);
        Wide::store2(y1 + 1, y1 + ido + 1, ci1);
        wide_cplxmul<L, D>(cr2, ci2, wa2 + i);
        Wide::store2(y2, y2 + ido, cr2);
        Wide::store2(y2 + 1, y2 + ido + 1, ci2);
        wide_cplxmul<L, D>(cr3, ci3, wa3 + i);
        Wide::store2(y3, y3 + ido, cr3);
        Wide::store2(y3 + 1, y3 + ido + 1, ci3);
        keep_pointers(x0, x3, x6, y0, y1, y2, y3);
      }
    }
  }

  /// The butterfly for one element of the last pass, with [re | im] in one register: `bfly2()` for
  /// `ri2()`.
  /// @tparam D              the direction of the transform
  /// @param c               the block: four rows of one element each
  /// @param y0, y1, y2, y3  get the outputs for the legs 0 to 3
  template <Direction D>
  static ALWAYS_INLINE(void) bfly_ri(const Vec* RESTRICT c, WideVec& y0, WideVec& y1, WideVec& y2,
                                     WideVec& y3)
  {
    const WideVec c0 = Wide::load(c), c1 = Wide::load(c + 2), c2 = Wide::load(c + 4),
                  c3 = Wide::load(c + 6);
    const WideVec t1 = Wide::sub(c0, c2), t2 = Wide::add(c0, c2), t3 = Wide::add(c1, c3),
                  t4 = wide_sub_times_i<L>(c1, c3);
    y0               = Wide::add(t2, t3);
    y1               = wide_add_signed<L, D>(t1, t4);
    y2               = Wide::sub(t2, t3);
    y3               = wide_sub_signed<L, D>(t1, t4);
  }

  /**
  The loop of the last pass with one element per register, [re | im] (`butterflies.hpp`). There are
  no twiddles.

  With E = 2, each step computes two elements, which come from two neighbouring blocks. Each output
  stream then gets a whole 64-byte line, by two stores of 32 bytes one directly after the other.

  @tparam F            the flags. Only `PASS_PREFETCH` has an effect here.
  @tparam D            the direction of the transform
  @tparam E            the elements in a step, 1 or 2. For 2, `l1` must be even.
  @tparam Interleaved  whether the output is interleaved
  @param l1            the number of blocks
  @param cc, ch        the input and the output
  */
  template <int F, Direction D, int E, bool Interleaved>
  static ALWAYS_INLINE(void) ri2(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    const int leg_size = 2 * l1;
    for (int k = 0; k < leg_size; k += 2 * E) {
      // With pointers that step instead, Clang needs one more instruction in the loop.
      const Vec* x = cc + 4 * k;
      Vec*       y = ch + k;
      WideVec    y0, y1, y2, y3;

      [[maybe_unused]] WideVec z0, z1, z2, z3;  // the second element
      if (F & PASS_PREFETCH) prefetch_rows<L, 4>(y, leg_size);
      bfly_ri<D>(x, y0, y1, y2, y3);
      if constexpr (E == 2) bfly_ri<D>(x + 8, z0, z1, z2, z3);
      wide_store_element<L, Interleaved>(y, 0, y0);
      if constexpr (E == 2) wide_store_element<L, Interleaved>(y, 2, z0);
      wide_store_element<L, Interleaved>(y, leg_size, y1);
      if constexpr (E == 2) wide_store_element<L, Interleaved>(y, leg_size + 2, z1);
      wide_store_element<L, Interleaved>(y, 2 * leg_size, y2);
      if constexpr (E == 2) wide_store_element<L, Interleaved>(y, 2 * leg_size + 2, z2);
      wide_store_element<L, Interleaved>(y, 3 * leg_size, y3);
      if constexpr (E == 2) wide_store_element<L, Interleaved>(y, 3 * leg_size + 2, z3);
    }
  }

  /// Chooses the loops for a kernel with the flags `F`. A kernel for whole lines does two elements
  /// at a time only if they can be paired: if a row has an even number of elements, or in the last
  /// pass if the number of blocks is even. Else it does one at a time.
  /// @tparam F             the flags of the kernel
  /// @tparam D             the direction of the transform
  /// @param ido, l1        the vectors in a row, and the number of blocks
  /// @param cc, ch         the input and the output
  /// @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  template <int F, Direction D>
  static ALWAYS_INLINE(void) body(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  [[maybe_unused]] const Scalar* wa1,
                                  [[maybe_unused]] const Scalar* wa2,
                                  [[maybe_unused]] const Scalar* wa3)
  {
    if constexpr ((F & PASS_RE_IM_4) != 0) {
      assume(ido == 2);
      if ((F & PASS_WHOLE_LINES) && l1 % 2 == 0) ri2<F, D, 2, false>(l1, cc, ch);
      else ri2<F, D, 1, false>(l1, cc, ch);
    } else if constexpr ((F & PASS_TWO_ROWS) != 0) {
      assume(ido > 2 && l1 % 2 == 0);
      rows2<F, D>(ido, l1, cc, ch, wa1, wa2, wa3);
    } else if ((F & PASS_WHOLE_LINES) && (ido == 2 ? l1 % 2 == 0 : ido % 4 == 0)) {
      steps<F, D, 2>(ido, l1, cc, ch, wa1, wa2, wa3);
    } else {
      steps<F, D, 1>(ido, l1, cc, ch, wa1, wa2, wa3);
    }
  }

  /// The loop of the last pass of a backward transform, with interleaved output. The butterflies
  /// are those of `body()`, so the values have the same bits.
  /// @tparam F      the flags. With `PASS_WHOLE_LINES`, each step does two elements, as in
  ///                `steps()`, and `l1` must be even.
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  template <int F>
  static ALWAYS_INLINE(void) body_interleaved(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    constexpr int E = F & PASS_WHOLE_LINES ? 2 : 1;
    assert(l1 % E == 0);
    if constexpr ((F & PASS_RE_IM_4) != 0) {
      ri2<F, PFFFT_BACKWARD, E, true>(l1, cc, ch);
      return;
    }
    const int leg_size = 2 * l1;
    for (int k = 0; k < leg_size; k += 2 * E, ch += 2 * E, cc += 8 * E) {
      Reg                  o[8];  // the outputs of the first element
      [[maybe_unused]] Reg q[8];  // those of the second one
      if (F & PASS_PREFETCH) prefetch_rows<L, 4>(ch, leg_size);
      bfly2<PFFFT_BACKWARD>(cc, o, 2);
      if constexpr (E == 1) {
        for (int j = 0; j < 4; ++j) {
          const Reg re = o[2 * j], im = o[2 * j + 1];
          INTERLEAVE2_AT(re, im, ch, j * leg_size);
        }
      } else {
        bfly2<PFFFT_BACKWARD>(cc + 8, q, 2);
        for (int j = 0; j < 4; ++j) {
          Reg a0, a1, a2, a3;
          INTERLEAVE2(o[2 * j], o[2 * j + 1], a0, a1);
          INTERLEAVE2(q[2 * j], q[2 * j + 1], a2, a3);
          ch[j * leg_size]     = a0;
          ch[j * leg_size + 1] = a1;
          ch[j * leg_size + 2] = a2;
          ch[j * leg_size + 3] = a3;
        }
      }
    }
  }

  /// The kernel for both directions.
  /// @tparam F             the flags of the kernel, one of the sets in the comment of the struct
  /// @param ido, l1        the vectors in a row, and the number of blocks
  /// @param cc, ch         the input and the output
  /// @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  /// @param sign           the sign of the transform
  template <int F>
  static NEVER_INLINE(void) passf4(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   Scalar sign)
  {
    if (sign < 0) {
      body<F, PFFFT_FORWARD>(ido, l1, cc, ch, wa1, wa2, wa3);
    } else {
      body<F, PFFFT_BACKWARD>(ido, l1, cc, ch, wa1, wa2, wa3);
    }
  }

  /**
  The kernel for the last pass of a backward transform with interleaved output. The pass and the
  sweep that would interleave its output are fused.

  Unlike `passf4()`, this is a single function, which has the loops for all flags inside.

  @param l1      the number of blocks
  @param cc, ch  the input and the output
  @param flags   the flags of the pass
  */
  static NEVER_INLINE(void) passb4_interleaved(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                               int flags)
  {
    // With whole lines, a step of the loop does two blocks.
    if (l1 % 2 == 1) flags &= ~PASS_WHOLE_LINES;
    with_flags<L, 0, PASS_RE_IM_4 | lines | PASS_PREFETCH>(
        flags, [&](auto F) ALWAYS_INLINE_LAMBDA { body_interleaved<F>(l1, cc, ch); });
  }

  /**
  Runs the pass, with one of these kernels:
  - the [re | im] kernel, if this is the last pass (`ido` is 2) and `flags` has `PASS_RE_IM_4`;
  - else the kernel with two rows per register, if `flags` has `PASS_TWO_ROWS` and not
    `PASS_WHOLE_LINES`, the pass has twiddles (`ido` > 2), and `l1` is even;
  - else the kernel with one vector per register.

  @param flags      the flags of the pass
  @param ido, l1    the vectors in a row, and the number of blocks
  @param cc, ch     the input and the output
  @param wa         the twiddles of the pass: `ido` scalars for each leg, from leg 1 on
  @param sign       the sign of the transform, from `sign_of()`
  */
  static ALWAYS_INLINE(void) call(int flags, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa, int sign)
  {
    const auto kernel = [&](auto F) ALWAYS_INLINE_LAMBDA {
      passf4<F>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido, sign);
    };
    if (L::has_wide && ido == 2 && (flags & PASS_RE_IM_4)) {
      with_line_flags<L, PASS_RE_IM_4, lines, false>(flags, kernel);
    } else if (L::has_wide_rows && (flags & (PASS_TWO_ROWS | PASS_WHOLE_LINES)) == PASS_TWO_ROWS &&
               ido > 2 && l1 % 2 == 0)
    {
      with_flags<L, PASS_TWO_ROWS, PASS_PREFETCH>(flags, kernel);
    } else {
      with_line_flags<L, 0, lines, false>(flags, kernel);
    }
  }

  /// Runs the last pass of a backward transform and stores the output interleaved.
  /// @param flags   the flags of the pass
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  static ALWAYS_INLINE(void) backward_interleaved(int flags, int l1, const Vec* RESTRICT cc,
                                                  Vec* RESTRICT ch)
  {
    passb4_interleaved(l1, cc, ch, flags);
  }
};
}  // namespace

namespace {
/**
The complex pass of radix 5. It has one kernel, `passf5()`, which uses no flags.

This pass does not prefetch: with prefetches, float loses about as much as double gains
(docs/tuning.md).

@tparam L  the layout
*/
template <class L> struct CplxPass<L, 5>
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// sin(2*pi/5) and sin(4*pi/5). The callers of `bfly()` multiply them by the sign.
  static constexpr Scalar sin1 = Scalar(0.95105651629515357212);
  static constexpr Scalar sin2 = Scalar(0.58778525229247312917);

  /**
  The butterfly for one element, with its twiddles. `body()` calls it, and also `SplitTop::bfly5()`
  (`split_top.hpp`).

  @tparam D              the direction of the transform
  @param c               the input of row 0: the real parts at `c[0]`, the imaginary parts at
                         `c[1]`. Those of row j are at `c[j*s]` and `c[j*s+1]`.
  @param s               the distance of the inputs, in vectors
  @param w1, w2, w3, w4  the twiddles of the legs 1 to 4 for this element, two scalars each
  @param ti11, ti12      `sign * sin1` and `sign * sin2`
  @param d               the output for leg 0, in the same form. The output for leg j is at
                         `d[j*ds]` and `d[j*ds+1]`.
  @param ds              the distance of the outputs, in vectors

  `body()` computes `ti11` and `ti12` once, before its loop. `LD_PS1` can need its argument in
  memory. If the two values are variables of this function, GCC for 32-bit Arm stores them again for
  each element. If they are static constants, the pass is slower there too (docs/tuning.md).

  The pointers `c` and `d` are not `RESTRICT`. If they are, GCC for 64-bit Arm makes the loop of
  `SplitTop::body()` longer for double.
  */
  template <Direction D>
  static ALWAYS_INLINE(void) bfly(const Vec* c, int s, const Scalar* w1, const Scalar* w2,
                                  const Scalar* w3, const Scalar* w4, const Scalar& ti11,
                                  const Scalar& ti12, Vec* d, int ds)
  {
    // The outputs before the twiddles are
    //     1 and 4:  (cr1 -+ ci4) + i*(ci1 +- cr4)
    //     2 and 3:  (cr2 -+ ci3) + i*(ci2 +- cr3)
    // The sign of the transform is in ti11 and ti12.
    static const Scalar tr11 = Scalar(0.30901699437494742410);   // cos(2*pi/5) = (sqrt(5)-1)/4
    static const Scalar tr12 = Scalar(-0.80901699437494742410);  // cos(4*pi/5) = -(sqrt(5)+1)/4
    const Reg           ti4  = VSUB(c[s + 1], c[4 * s + 1]);
    const Reg           ti1  = VADD(c[s + 1], c[4 * s + 1]);
    const Reg           ti3  = VSUB(c[2 * s + 1], c[3 * s + 1]);
    const Reg           ti2  = VADD(c[2 * s + 1], c[3 * s + 1]);
    const Reg           tr4  = VSUB(c[s], c[4 * s]);
    const Reg           tr1  = VADD(c[s], c[4 * s]);
    const Reg           tr3  = VSUB(c[2 * s], c[3 * s]);
    const Reg           tr2  = VADD(c[2 * s], c[3 * s]);
    d[0]                     = VADD(c[0], VADD(tr1, tr2));
    d[1]                     = VADD(c[1], VADD(ti1, ti2));
    const Reg     cr1        = VADD(c[0], SVMADD(tr11, tr1, SVMUL(tr12, tr2)));
    const Reg     ci1        = VADD(c[1], SVMADD(tr11, ti1, SVMUL(tr12, ti2)));
    const Reg     cr2        = VADD(c[0], SVMADD(tr12, tr1, SVMUL(tr11, tr2)));
    const Reg     ci2        = VADD(c[1], SVMADD(tr12, ti1, SVMUL(tr11, ti2)));
    const Reg     cr4        = SVMADD(ti11, tr4, SVMUL(ti12, tr3));
    const Reg     ci4        = SVMADD(ti11, ti4, SVMUL(ti12, ti3));
    const Reg     cr3        = SVNMADD(ti11, tr3, SVMUL(ti12, tr4));
    const Reg     ci3        = SVNMADD(ti11, ti3, SVMUL(ti12, ti4));
    Reg           dr2        = VSUB(cr2, ci3);
    Reg           dr3        = VADD(cr2, ci3);
    Reg           di2        = VADD(ci2, cr3);
    Reg           di3        = VSUB(ci2, cr3);
    Reg           dr4        = VADD(cr1, ci4);
    Reg           dr1        = VSUB(cr1, ci4);
    Reg           di4        = VSUB(ci1, cr4);
    Reg           di1        = VADD(ci1, cr4);
    constexpr int sign       = sign_of(D);
    const Scalar  wr1 = w1[0], wi1 = sign * w1[1];
    const Scalar  wr2 = w2[0], wi2 = sign * w2[1];
    const Scalar  wr3 = w3[0], wi3 = sign * w3[1];
    const Scalar  wr4 = w4[0], wi4 = sign * w4[1];
    VCPLXMUL(dr1, di1, LD_PS1(wr1), LD_PS1(wi1));
    d[ds]     = dr1;
    d[ds + 1] = di1;
    VCPLXMUL(dr2, di2, LD_PS1(wr2), LD_PS1(wi2));
    d[2 * ds]     = dr2;
    d[2 * ds + 1] = di2;
    VCPLXMUL(dr3, di3, LD_PS1(wr3), LD_PS1(wi3));
    d[3 * ds]     = dr3;
    d[3 * ds + 1] = di3;
    VCPLXMUL(dr4, di4, LD_PS1(wr4), LD_PS1(wi4));
    d[4 * ds]     = dr4;
    d[4 * ds + 1] = di4;
  }

  /// The loops over the blocks and the elements.
  /// @tparam D                  the direction of the transform
  /// @param ido, l1             the vectors in a row, and the number of blocks
  /// @param cc, ch              the input and the output
  /// @param wa1, wa2, wa3, wa4  the twiddles of the legs 1 to 4
  template <Direction D>
  static ALWAYS_INLINE(void) body(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar* wa4)
  {
    constexpr int sign = sign_of(D);
    const Scalar  ti11 = sin1 * sign, ti12 = sin2 * sign;
    const int     leg_size = l1 * ido;
    assert(ido >= 2);
    for (int k = 0; k < leg_size; k += ido, cc += 5 * ido, ch += ido) {
      for (int i = 0; i < ido - 1; i += 2) {
        bfly<D>(cc + i, ido, wa1 + i, wa2 + i, wa3 + i, wa4 + i, ti11, ti12, ch + i, leg_size);
      }
    }
  }

  /// The kernel for both directions.
  /// @param ido, l1             the vectors in a row, and the number of blocks
  /// @param cc, ch              the input and the output
  /// @param wa1, wa2, wa3, wa4  the twiddles of the legs 1 to 4
  /// @param sign                the sign of the transform
  static NEVER_INLINE(void) passf5(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4, Scalar sign)
  {
    if (sign < 0) {
      body<PFFFT_FORWARD>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    } else {
      body<PFFFT_BACKWARD>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    }
  }

  /// Runs the pass. The flags have no effect.
  /// @param ido, l1    the vectors in a row, and the number of blocks
  /// @param cc, ch     the input and the output
  /// @param wa         the twiddles of the pass: `ido` scalars for each leg, from leg 1 on
  /// @param sign       the sign of the transform, from `sign_of()`
  static ALWAYS_INLINE(void) call(int /* flags */, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa, int sign)
  {
    passf5(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido, wa + 3 * ido, sign);
  }
};
}  // namespace

#endif  // PFFFT_FFT_PASSES_RADIX_COMPLEX_2_TO_5_HPP
