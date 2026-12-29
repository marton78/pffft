// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The real passes of radix 5, 8 and 6: `RealPass<L, 5>`, `RealPass<L, 8>` and `RealPass<L, 6>`.

`passes.hpp` calls the function `call()` of these structs. The comment at the top of
`radix_real_2_3.hpp` explains what a real pass computes and in which order a block is stored.
`CplxPass` in `radix.hpp` describes `call()` and the other parts of the structs.

`butterflies.hpp` explains rows, blocks, legs and pairs, the names of the variables, and where the
twiddles of a leg and a pair are in `wa`. `pass_policy.hpp` has the flags, `with_flags()`,
`prefetch()` and `prefetch_rows()`. The macros compute with whole vectors. `simd/pf_ops.h` defines
them. For example, `SVMADD(f,v,c)` is `c+f*v` and `SVNMADD(f,v,c)` is `c-f*v`, where f is a scalar.
`VCPLXMUL(ar,ai,br,bi)` multiplies the complex number in ar and ai by b and overwrites ar and ai
with the product. `VCPLXMULCONJ` does the same with the conjugate of b.

The passes of radix 8 and 6 only exist for `ido` = 1, that is for rows of one vector. They have no
pairs and no twiddles. `factorize_real()` in `factors.hpp` uses at most one of these factors, and
puts it at the end of the list, where `ido` is 1. The backward transform runs the passes in the
order of the list, the forward transform from the end to the start. So a pass of radix 8 or 6 is the
first pass of a forward transform and the last pass of a backward transform.
*/

#ifndef PFFFT_FFT_PASSES_RADIX_REAL_5_8_6_HPP
#define PFFFT_FFT_PASSES_RADIX_REAL_5_8_6_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "../math_constants.hpp"
#include "pass_policy.hpp"
#include "radix.hpp"

#include <cassert>

namespace {
/**
The real pass of radix 5. Its kernels are `radf5<F>()` and `radb5<F>()`, where F is 0 or
`PASS_PREFETCH`.

The parts and the loops are those of the radix-3 pass in `radix_real_2_3.hpp`: `bodyf()` and
`bodyb()` first handle the first elements of all blocks. Then `rowsf()` and `rowsb()` handle the
pairs and, if `ido` is even, the last elements.

@tparam L  the layout
*/
template <class L> struct RealPass<L, 5>
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// The constants of the butterflies: `tr11` = cos(2*pi/5) = (sqrt(5)-1)/4, `ti11` = sin(2*pi/5),
  /// `tr12` = cos(4*pi/5) = -(sqrt(5)+1)/4 and `ti12` = sin(4*pi/5).
  static constexpr Scalar tr11       = Scalar(0.30901699437494742410);
  static constexpr Scalar ti11       = Scalar(0.95105651629515357212);
  static constexpr Scalar minus_ti11 = -ti11;
  static constexpr Scalar tr12       = Scalar(-0.80901699437494742410);
  static constexpr Scalar ti12       = Scalar(0.58778525229247312917);

  /// The loops over the blocks and the pairs of the forward pass. With `Even`, also the last
  /// elements.
  /// @tparam F                  the flags. Only `PASS_PREFETCH` has an effect.
  /// @tparam Even               whether `ido` is even
  /// @param ido, l1             the vectors in a row, and the number of blocks
  /// @param cc, ch              the input and the output
  /// @param wa1, wa2, wa3, wa4  the twiddles of the legs 1 to 4
  template <int F, bool Even>
  static ALWAYS_INLINE(void) rowsf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4)
  {
    for (int k = 0; k < l1; ++k) {
      // row k of the legs 0 to 4
      const Vec* cc0 = cc + k * ido;
      const Vec* cc1 = cc0 + l1 * ido;
      const Vec* cc2 = cc1 + l1 * ido;
      const Vec* cc3 = cc2 + l1 * ido;
      const Vec* cc4 = cc3 + l1 * ido;
      // the rows 0 to 4 of the block
      Vec* ch0 = ch + 5 * k * ido;
      Vec* ch1 = ch0 + ido;
      Vec* ch2 = ch1 + ido;
      Vec* ch3 = ch2 + ido;
      Vec* ch4 = ch3 + ido;
      for (int i = 2; i < ido; i += 2) {
        const int ic = ido - i;
        // the pair (i-1, i) of the legs and of the rows 0, 2 and 4 of the block
        const Vec* x0 = cc0 + i - 1;
        const Vec* x1 = cc1 + i - 1;
        const Vec* x2 = cc2 + i - 1;
        const Vec* x3 = cc3 + i - 1;
        const Vec* x4 = cc4 + i - 1;
        Vec*       y0 = ch0 + i - 1;
        Vec*       y2 = ch2 + i - 1;
        Vec*       y4 = ch4 + i - 1;
        // the mirrored pair (ic-1, ic) of the rows 1 and 3 of the block
        Vec* y1 = ch1 + ic - 1;
        Vec* y3 = ch3 + ic - 1;
        if (F & PASS_PREFETCH) {
          prefetch<L, +1>(ch0 + i - 1, ch2 + i - 1, ch4 + i - 1);
          prefetch<L, -1>(ch1 + ic - 1, ch3 + ic - 1);
        }
        // z_0 is the pair of leg 0, and z_j is that of leg j times the conjugate of its twiddle
        // (radix_real_2_3.hpp, at the top). dr_j + i*di_j is the conjugate of z_j here, because the
        // code multiplies the twiddle by the conjugate of the pair. The butterfly computes
        //     f_0      = z_0 + z_1 + z_2 + z_3 + z_4
        //     f_1, f_4 = (tr1 -+ tr4) + i*(ti1 +- ti4)
        //     f_2, f_3 = (tr2 -+ tr3) + i*(ti2 +- ti3)
        // The rows 0, 2 and 4 get f_0, f_1 and f_2. The rows 1 and 3 get the conjugates of f_4 and
        // f_3. The letters r and i in the names say to which part of the results a value belongs:
        // ci4 is a difference of real parts, but goes into imaginary parts.
        Reg dr1 = LD_PS1(wa1[i - 2]), di1 = LD_PS1(wa1[i - 1]);
        Reg dr2 = LD_PS1(wa2[i - 2]), di2 = LD_PS1(wa2[i - 1]);
        Reg dr3 = LD_PS1(wa3[i - 2]), di3 = LD_PS1(wa3[i - 1]);
        Reg dr4 = LD_PS1(wa4[i - 2]), di4 = LD_PS1(wa4[i - 1]);
        VCPLXMULCONJ(dr1, di1, x1[0], x1[1]);
        VCPLXMULCONJ(dr2, di2, x2[0], x2[1]);
        VCPLXMULCONJ(dr3, di3, x3[0], x3[1]);
        VCPLXMULCONJ(dr4, di4, x4[0], x4[1]);
        const Reg cr1 = VADD(dr1, dr4);
        const Reg ci4 = VSUB(dr4, dr1);
        const Reg cr4 = VSUB(di1, di4);
        const Reg ci1 = VADD(di1, di4);
        const Reg cr2 = VADD(dr2, dr3);
        const Reg ci3 = VSUB(dr3, dr2);
        const Reg cr3 = VSUB(di2, di3);
        const Reg ci2 = VADD(di2, di3);
        y0[0]         = VADD(x0[0], VADD(cr1, cr2));
        y0[1]         = VSUB(x0[1], VADD(ci1, ci2));
        const Reg tr1 = VADD(x0[0], SVMADD(tr11, cr1, SVMUL(tr12, cr2)));
        const Reg ti1 = VSUB(x0[1], SVMADD(tr11, ci1, SVMUL(tr12, ci2)));
        const Reg tr2 = VADD(x0[0], SVMADD(tr12, cr1, SVMUL(tr11, cr2)));
        const Reg ti2 = VSUB(x0[1], SVMADD(tr12, ci1, SVMUL(tr11, ci2)));
        const Reg tr4 = SVMADD(ti11, cr4, SVMUL(ti12, cr3));
        const Reg ti4 = SVMADD(ti11, ci4, SVMUL(ti12, ci3));
        const Reg tr3 = SVNMADD(ti11, cr3, SVMUL(ti12, cr4));
        const Reg ti3 = SVNMADD(ti11, ci3, SVMUL(ti12, ci4));
        y2[0]         = VSUB(tr1, tr4);
        y1[0]         = VADD(tr1, tr4);
        y2[1]         = VADD(ti1, ti4);
        y1[1]         = VSUB(ti4, ti1);
        y4[0]         = VSUB(tr2, tr3);
        y3[0]         = VADD(tr2, tr3);
        y4[1]         = VADD(ti2, ti3);
        y3[1]         = VSUB(ti3, ti2);
      }
      if constexpr (Even) {
        // The last elements n_j. Their outputs X_m are a DFT whose frequencies are shifted by half
        // a step. So X_0 and X_1 are complex, and X_2 is real. The comment of the radix-3 pass
        // (radix_real_2_3.hpp) has the formulas. For p = 5, they give
        //     re X_0 = n_0 - cos(pi/5)   * (n_4 - n_1) + cos(2*pi/5) * (n_2 - n_3)
        //     im X_0 =     - sin(pi/5)   * (n_1 + n_4) - sin(2*pi/5) * (n_2 + n_3)
        //     re X_1 = n_0 + cos(2*pi/5) * (n_4 - n_1) - cos(pi/5)   * (n_2 - n_3)
        //     im X_1 =     - sin(2*pi/5) * (n_1 + n_4) + sin(pi/5)   * (n_2 + n_3)
        //     X_2    = n_0 - n_1 + n_2 - n_3 + n_4
        // Here cos(pi/5) is -tr12, and sin(pi/5) is ti12.
        const Reg n0 = cc0[ido - 1];
        const Reg a  = VSUB(cc4[ido - 1], cc1[ido - 1]);  // n_4 - n_1
        const Reg b  = VSUB(cc2[ido - 1], cc3[ido - 1]);  // n_2 - n_3
        const Reg c  = VADD(cc1[ido - 1], cc4[ido - 1]);  // n_1 + n_4
        const Reg d  = VADD(cc2[ido - 1], cc3[ido - 1]);  // n_2 + n_3
        ch0[ido - 1] = VADD(n0, SVMADD(tr12, a, SVMUL(tr11, b)));
        ch1[0]       = SVNMADD(ti12, c, SVMUL(minus_ti11, d));
        ch2[ido - 1] = VADD(n0, SVMADD(tr11, a, SVMUL(tr12, b)));
        ch3[0]       = SVNMADD(ti11, c, SVMUL(ti12, d));
        ch4[ido - 1] = VADD(n0, VADD(a, b));
      }
    }
  }

  /// The loops of the forward pass: the first elements, and then `rowsf()` for the rest.
  /// @tparam F                  the flags. Only `PASS_PREFETCH` has an effect.
  /// @param ido, l1             the vectors in a row, and the number of blocks
  /// @param cc, ch              the input and the output
  /// @param wa1, wa2, wa3, wa4  the twiddles of the legs 1 to 4
  template <int F>
  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4)
  {
    const int leg_size = l1 * ido;
    Vec*      block    = ch;
    for (int k = 0; k < leg_size; k += ido, block += 5 * ido) {
      const Vec* leg0 = cc + k;
      const Reg  x0 = leg0[0], x1 = leg0[leg_size], x2 = leg0[2 * leg_size];
      const Reg  x3 = leg0[3 * leg_size], x4 = leg0[4 * leg_size];
      const Reg  cr1     = VADD(x4, x1);
      const Reg  ci4     = VSUB(x4, x1);
      const Reg  cr2     = VADD(x3, x2);
      const Reg  ci3     = VSUB(x3, x2);
      block[0]           = VADD(x0, VADD(cr1, cr2));
      block[2 * ido - 1] = VADD(x0, SVMADD(tr11, cr1, SVMUL(tr12, cr2)));
      block[2 * ido]     = SVMADD(ti11, ci4, SVMUL(ti12, ci3));
      block[4 * ido - 1] = VADD(x0, SVMADD(tr12, cr1, SVMUL(tr11, cr2)));
      block[4 * ido]     = SVNMADD(ti11, ci3, SVMUL(ti12, ci4));
    }
    if (ido == 1) return;
    if (ido & 1) {
      rowsf<F, false>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    } else {
      rowsf<F, true>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    }
  }

  /// The loops over the blocks and the pairs of the backward pass. With `Even`, also the last
  /// elements.
  /// @tparam F                  the flags. Only `PASS_PREFETCH` has an effect.
  /// @tparam Even               whether `ido` is even
  /// @param ido, l1             the vectors in a row, and the number of blocks
  /// @param cc, ch              the input and the output
  /// @param wa1, wa2, wa3, wa4  the twiddles of the legs 1 to 4
  template <int F, bool Even>
  static ALWAYS_INLINE(void) rowsb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4)
  {
    for (int k = 0; k < l1; ++k) {
      // the rows 0 to 4 of the block
      const Vec* cc0 = cc + 5 * k * ido;
      const Vec* cc1 = cc0 + ido;
      const Vec* cc2 = cc1 + ido;
      const Vec* cc3 = cc2 + ido;
      const Vec* cc4 = cc3 + ido;
      // row k of the legs 0 to 4
      Vec* ch0 = ch + k * ido;
      Vec* ch1 = ch0 + l1 * ido;
      Vec* ch2 = ch1 + l1 * ido;
      Vec* ch3 = ch2 + l1 * ido;
      Vec* ch4 = ch3 + l1 * ido;
      for (int i = 2; i < ido; i += 2) {
        const int ic = ido - i;
        // the pair (i-1, i) of the rows 0, 2 and 4 of the block and of the legs
        const Vec* x0 = cc0 + i - 1;
        const Vec* x2 = cc2 + i - 1;
        const Vec* x4 = cc4 + i - 1;
        Vec*       y0 = ch0 + i - 1;
        Vec*       y1 = ch1 + i - 1;
        Vec*       y2 = ch2 + i - 1;
        Vec*       y3 = ch3 + i - 1;
        Vec*       y4 = ch4 + i - 1;
        // the mirrored pair (ic-1, ic) of the rows 1 and 3 of the block
        const Vec* x1 = cc1 + ic - 1;
        const Vec* x3 = cc3 + ic - 1;
        if (F & PASS_PREFETCH)
          prefetch<L, +1>(ch0 + i - 1, ch1 + i - 1, ch2 + i - 1, ch3 + i - 1, ch4 + i - 1);
        // x0, x2 and x4 are f_0, f_1 and f_2. x1 and x3 are the conjugates of f_4 and f_3. The
        // butterfly computes
        //     z_0      = f_0 + f_1 + f_2 + f_3 + f_4
        //     z_1, z_4 = (cr1 -+ ci4) + i*(ci1 +- cr4)
        //     z_2, z_3 = (cr2 -+ ci3) + i*(ci2 +- cr3)
        // Leg j gets z_j times its twiddle.
        const Reg ti4 = VADD(x2[1], x1[1]);
        const Reg ti1 = VSUB(x2[1], x1[1]);
        const Reg ti3 = VADD(x4[1], x3[1]);
        const Reg ti2 = VSUB(x4[1], x3[1]);
        const Reg tr4 = VSUB(x2[0], x1[0]);
        const Reg tr1 = VADD(x2[0], x1[0]);
        const Reg tr3 = VSUB(x4[0], x3[0]);
        const Reg tr2 = VADD(x4[0], x3[0]);
        y0[0]         = VADD(x0[0], VADD(tr1, tr2));
        y0[1]         = VADD(x0[1], VADD(ti1, ti2));
        const Reg cr1 = VADD(x0[0], SVMADD(tr11, tr1, SVMUL(tr12, tr2)));
        const Reg ci1 = VADD(x0[1], SVMADD(tr11, ti1, SVMUL(tr12, ti2)));
        const Reg cr2 = VADD(x0[0], SVMADD(tr12, tr1, SVMUL(tr11, tr2)));
        const Reg ci2 = VADD(x0[1], SVMADD(tr12, ti1, SVMUL(tr11, ti2)));
        const Reg cr4 = SVMADD(ti11, tr4, SVMUL(ti12, tr3));
        const Reg ci4 = SVMADD(ti11, ti4, SVMUL(ti12, ti3));
        const Reg cr3 = SVNMADD(ti11, tr3, SVMUL(ti12, tr4));
        const Reg ci3 = SVNMADD(ti11, ti3, SVMUL(ti12, ti4));
        Reg       dr2 = VSUB(cr2, ci3);
        Reg       dr3 = VADD(cr2, ci3);
        Reg       di2 = VADD(ci2, cr3);
        Reg       di3 = VSUB(ci2, cr3);
        Reg       dr4 = VADD(cr1, ci4);
        Reg       dr1 = VSUB(cr1, ci4);
        Reg       di4 = VSUB(ci1, cr4);
        Reg       di1 = VADD(ci1, cr4);
        VCPLXMUL(dr1, di1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
        VCPLXMUL(dr2, di2, LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]));
        VCPLXMUL(dr3, di3, LD_PS1(wa3[i - 2]), LD_PS1(wa3[i - 1]));
        VCPLXMUL(dr4, di4, LD_PS1(wa4[i - 2]), LD_PS1(wa4[i - 1]));

        y1[0] = dr1;
        y1[1] = di1;
        y2[0] = dr2;
        y2[1] = di2;
        y3[0] = dr3;
        y3[1] = di3;
        y4[0] = dr4;
        y4[1] = di4;
      }
      if constexpr (Even) {
        // The last elements n_j, from the X_m of the shifted DFT. X_2 is real. The formula in the
        // comment of the radix-3 pass (radix_real_2_3.hpp) gives
        //     r0 = 2 * re X_0,  i0 = 2 * im X_0,  r1 = 2 * re X_1,  i1 = 2 * im X_1,  q = X_2
        //     p1 = q - cos(pi/5)   * r0 + cos(2*pi/5) * r1
        //     p2 = q + cos(2*pi/5) * r0 - cos(pi/5)   * r1
        //     s1 =   - sin(pi/5)   * i0 - sin(2*pi/5) * i1
        //     s2 =   - sin(2*pi/5) * i0 + sin(pi/5)   * i1
        //     n_0 = q + r0 + r1,  n_1 = s1 - p1,  n_2 = s2 + p2,  n_3 = s2 - p2,  n_4 = s1 + p1
        const Reg q  = cc4[ido - 1];
        const Reg r0 = VADD(cc0[ido - 1], cc0[ido - 1]);
        const Reg i0 = VADD(cc1[0], cc1[0]);
        const Reg r1 = VADD(cc2[ido - 1], cc2[ido - 1]);
        const Reg i1 = VADD(cc3[0], cc3[0]);
        const Reg p1 = VADD(q, SVMADD(tr12, r0, SVMUL(tr11, r1)));
        const Reg p2 = VADD(q, SVMADD(tr11, r0, SVMUL(tr12, r1)));
        const Reg s1 = SVNMADD(ti12, i0, SVMUL(minus_ti11, i1));
        const Reg s2 = SVNMADD(ti11, i0, SVMUL(ti12, i1));
        ch0[ido - 1] = VADD(q, VADD(r0, r1));
        ch1[ido - 1] = VSUB(s1, p1);
        ch2[ido - 1] = VADD(s2, p2);
        ch3[ido - 1] = VSUB(s2, p2);
        ch4[ido - 1] = VADD(s1, p1);
      }
    }
  }

  /// The loops of the backward pass: the first elements, and then `rowsb()` for the rest.
  /// @tparam F                  the flags. Only `PASS_PREFETCH` has an effect.
  /// @param ido, l1             the vectors in a row, and the number of blocks
  /// @param cc, ch              the input and the output
  /// @param wa1, wa2, wa3, wa4  the twiddles of the legs 1 to 4
  template <int F>
  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4)
  {
    const int  leg_size = l1 * ido;
    const Vec* block    = cc;
    for (int k = 0; k < leg_size; k += ido, block += 5 * ido) {
      Vec*      leg0     = ch + k;
      const Reg x0       = block[0];
      const Reg ti4      = VADD(block[2 * ido], block[2 * ido]);
      const Reg ti3      = VADD(block[4 * ido], block[4 * ido]);
      const Reg tr1      = VADD(block[2 * ido - 1], block[2 * ido - 1]);
      const Reg tr2      = VADD(block[4 * ido - 1], block[4 * ido - 1]);
      leg0[0]            = VADD(x0, VADD(tr1, tr2));
      const Reg cr1      = VADD(x0, SVMADD(tr11, tr1, SVMUL(tr12, tr2)));
      const Reg cr2      = VADD(x0, SVMADD(tr12, tr1, SVMUL(tr11, tr2)));
      const Reg ci4      = SVMADD(ti11, ti4, SVMUL(ti12, ti3));
      const Reg ci3      = SVNMADD(ti11, ti3, SVMUL(ti12, ti4));
      leg0[leg_size]     = VSUB(cr1, ci4);
      leg0[2 * leg_size] = VSUB(cr2, ci3);
      leg0[3 * leg_size] = VADD(cr2, ci3);
      leg0[4 * leg_size] = VADD(cr1, ci4);
    }
    if (ido == 1) return;
    if (ido & 1) {
      rowsb<F, false>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    } else {
      rowsb<F, true>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    }
  }

  /// The kernel for the forward transform.
  /// @tparam F                  the flags: 0 or `PASS_PREFETCH`
  /// @param ido, l1             the vectors in a row, and the number of blocks
  /// @param cc, ch              the input and the output
  /// @param wa1, wa2, wa3, wa4  the twiddles of the legs 1 to 4
  template <int F>
  static NEVER_INLINE(void) radf5(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar* wa4)
  {
    bodyf<F>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
  }

  /// The kernel for the backward transform.
  /// @tparam F                  the flags: 0 or `PASS_PREFETCH`
  /// @param ido, l1             the vectors in a row, and the number of blocks
  /// @param cc, ch              the input and the output
  /// @param wa1, wa2, wa3, wa4  the twiddles of the legs 1 to 4
  template <int F>
  static NEVER_INLINE(void) radb5(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar* wa4)
  {
    bodyb<F>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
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
      if constexpr (D == PFFFT_FORWARD)
        radf5<F>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido, wa + 3 * ido);
      else radb5<F>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido, wa + 3 * ido);
    });
  }
};

/**
The real pass of radix 8, only for `ido` = 1.

The factor 8 takes the place of a 2 and a 4. This saves a pass over the data. Without the 8, the 2
would be the first factor in the list. Its pass would have only one block, with rows half as long as
the array, and would need twiddles.

A row is one vector here. So leg j of block k is the vector `cc[k+j*l1]` in the forward pass and
`ch[k+j*l1]` in the backward pass. Block k starts at `ch+8*k` in the forward pass and at `cc+8*k` in
the backward pass. It has the spectrum X of the 8 real values, in FFTPACK order:

    X_0, re X_1, im X_1, re X_2, im X_2, re X_3, im X_3, X_4

The kernels are:

    radf8            forward
    radf8_lines      forward, loads whole lines of the legs
    radb8<F>         backward, F is 0 or PASS_PREFETCH
    radb8_lines      backward, stores whole lines of the legs

The comment of `lines` explains the kernels for whole lines. They do not prefetch.

The backward pass does not divide by 8. The block has only one half of the spectrum, X_0 to X_4. The
other half are the conjugates of X_1 to X_3. So the backward butterfly takes the parts of X_1 to X_3
twice, which gives the factors 2 in the code.

The backward pass writes to eight places at once, `l1` vectors apart. On x86, it prefetches them
(`pass_policy.hpp`). The forward pass has no kernel with prefetches: it writes one block after the
other, and reads from eight places that the prefetchers of the hardware can follow.

@tparam L  the layout
*/
template <class L> struct RealPass<L, 8>
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// The forward butterfly: it computes one block from the eight legs. `split.hpp` uses it too.
  /// @tparam Int   the type of `l1`. The passes have an `int`, and `split.hpp` has a `size_t`. If
  ///               the parameter had one fixed type, one of the callers would convert its variable.
  ///               Clang then makes the loops longer.
  /// @param leg0   the vector of leg 0
  /// @param l1     the distance from one leg to the next, in vectors
  /// @param block  the block
  template <class Int>
  static ALWAYS_INLINE(void) firstf(const Vec* leg0, Int l1, Vec* block)
  {
    static const Scalar minus_hsqt2 = Scalar(-M_SQRT1_2);  // -sin(pi/4) = -1/sqrt(2)
    const Reg           x0 = leg0[0], x1 = leg0[1 * l1], x2 = leg0[2 * l1], x3 = leg0[3 * l1];
    const Reg           x4 = leg0[4 * l1], x5 = leg0[5 * l1], x6 = leg0[6 * l1], x7 = leg0[7 * l1];
    // X_0, X_2 and X_4 come from the DFT of length 4 of the sums a_j = x_j + x_(j+4).
    const Reg a0 = VADD(x0, x4), a1 = VADD(x1, x5), a2 = VADD(x2, x6), a3 = VADD(x3, x7);
    // X_1 and X_3 come from the DFT of length 4 of b_j * exp(-2*pi*i * j/8), with the differences
    // b_j = x_j - x_(j+4).
    const Reg b0 = VSUB(x0, x4), b1 = VSUB(x1, x5), b2 = VSUB(x2, x6), b3 = VSUB(x3, x7);
    const Reg s02 = VADD(a0, a2), s13 = VADD(a1, a3);
    const Reg t1 = SVMUL(minus_hsqt2, VSUB(b3, b1));
    const Reg t2 = SVMUL(minus_hsqt2, VADD(b1, b3));
    block[0]     = VADD(s02, s13);  // X_0
    block[1]     = VADD(b0, t1);    // re X_1
    block[2]     = VSUB(t2, b2);    // im X_1
    block[3]     = VSUB(a0, a2);    // re X_2
    block[4]     = VSUB(a3, a1);    // im X_2
    block[5]     = VSUB(b0, t1);    // re X_3
    block[6]     = VADD(b2, t2);    // im X_3
    block[7]     = VSUB(s02, s13);  // X_4
  }

  /// The backward butterfly: it computes the eight legs from one block. `split.hpp` uses it too.
  /// @tparam Int   the type of `l1`, as in `firstf()`
  /// @param block  the block
  /// @param leg0   the vector of leg 0
  /// @param l1     the distance from one leg to the next, in vectors
  template <class Int>
  static ALWAYS_INLINE(void) firstb(const Vec* block, Vec* leg0, Int l1)
  {
    static const Scalar two   = 2;
    static const Scalar sqrt2 = Scalar(M_SQRT2);
    const Reg           x0 = block[0], r1 = block[1], i1 = block[2], r2 = block[3];
    const Reg           i2 = block[4], r3 = block[5], i3 = block[6], x4 = block[7];
    // x0 and x4 have X_0 and X_4, and r1 + i*i1 is X_1, r2 + i*i2 is X_2, r3 + i*i3 is X_3. The
    // legs are e_j + o_j (leg j) and e_j - o_j (leg j+4) for j = 0 to 3. e_j comes from X_0, X_2
    // and X_4, and o_j from X_1 and X_3.
    const Reg s = VADD(x0, x4), d = VSUB(x0, x4);
    const Reg r2x2 = SVMUL(two, r2), i2x2 = SVMUL(two, i2);
    const Reg e0 = VADD(s, r2x2), e2 = VSUB(s, r2x2);
    const Reg e1 = VSUB(d, i2x2), e3 = VADD(d, i2x2);
    const Reg o0 = SVMUL(two, VADD(r1, r3));
    const Reg o2 = SVMUL(two, VSUB(i3, i1));
    // p and q come after o0 and o2, and not before them. With SSE2 in double precision, GCC then
    // uses the stack less.
    const Reg p = VSUB(r1, r3), q = VADD(i1, i3);
    const Reg o1 = SVMUL(sqrt2, VSUB(p, q));
    const Reg o3 = SVMUL(sqrt2, VADD(p, q));  // This is -o_3.
    // The outputs 0, 4, 2, 6 come before the others. Clang computes the sums in the order of the
    // stores. In this order, a Cortex-A55 waits less for the results.
    leg0[0 * l1] = VADD(e0, o0);
    leg0[4 * l1] = VSUB(e0, o0);
    leg0[2 * l1] = VADD(e2, o2);
    leg0[6 * l1] = VSUB(e2, o2);
    leg0[1 * l1] = VADD(e1, o1);
    leg0[5 * l1] = VSUB(e1, o1);
    leg0[3 * l1] = VSUB(e3, o3);
    leg0[7 * l1] = VADD(e3, o3);
  }

  /// The flag for the kernels `radf8_lines()` and `radb8_lines()`: `PASS_WHOLE_LINES`, or 0 if the
  /// layout does not have these kernels. Only layouts with eight lanes have them.
  ///
  /// A vector of these layouts has 32 bytes, so a cache line has two. The kernels load or store the
  /// two vectors of a line one directly after the other. In a long transform whose length is a
  /// power of 2, the lines of all eight legs belong to the same set of the L1 data cache. If the
  /// set has too few ways for them (docs/glossary.md, "set, way"), a line leaves the cache before
  /// the pass comes back for its second vector.
  static constexpr int lines = L::lanes == 8 && L::whole_lines ? PASS_WHOLE_LINES : 0;

  /// The loop over the blocks of the forward pass.
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  static ALWAYS_INLINE(void) bodyf(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    const Vec* RESTRICT cc_end = cc + l1;
    for (; cc < cc_end; cc += 1, ch += 8) firstf(cc, l1, ch);
  }

  /// The kernel for the forward transform.
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  static NEVER_INLINE(void) radf8(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyf(l1, cc, ch);
  }

  /// The kernel for the forward transform that loads whole lines. A step handles two blocks.
  /// @param l1      the number of blocks, an even number
  /// @param cc, ch  the input and the output
  static NEVER_INLINE(void) radf8_lines(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    for (int k = 0; k < l1; k += 2) {
      Vec even[8], odd[8];
      for (int j = 0; j < 8; ++j) {
        even[j] = cc[k + j * l1];
        odd[j]  = cc[k + j * l1 + 1];
        __asm__("" : : : "memory");  // Keeps the two loads together. GCC would separate them.
      }
      firstf(even, 1, ch + 8 * k);
      firstf(odd, 1, ch + 8 * k + 8);
    }
  }

  /// The kernel for the backward transform that stores whole lines. A step handles two blocks.
  /// @param l1      the number of blocks, an even number
  /// @param cc, ch  the input and the output
  static NEVER_INLINE(void) radb8_lines(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    for (int k = 0; k < l1; k += 2) {
      Vec even[8], odd[8];
      firstb(cc + 8 * k, even, 1);
      firstb(cc + 8 * k + 8, odd, 1);
      for (int j = 0; j < 8; ++j) {
        ch[k + j * l1]     = even[j];
        ch[k + j * l1 + 1] = odd[j];
      }
    }
  }

  /// The loop over the blocks of the backward pass.
  /// @tparam F      the flags. Only `PASS_PREFETCH` has an effect.
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  template <int F>
  static ALWAYS_INLINE(void) bodyb(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    // This loop has a counter and does not advance pointers as bodyf() does. With pointers and one
    // lane, Clang would put hundreds of instructions before the loop, to test whether the outputs
    // overlap.
    for (int k = 0; k < l1; ++k) {
      if (F & PASS_PREFETCH) prefetch_rows<L, 8>(ch + k, l1);
      firstb(cc + 8 * k, ch + k, l1);
    }
  }

  /// The kernel for the backward transform.
  /// @tparam F      the flags: 0 or `PASS_PREFETCH`
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  template <int F>
  static NEVER_INLINE(void) radb8(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyb<F>(l1, cc, ch);
  }

  /// Runs the pass, with the kernel for its flags. With the flag `lines` and an even `l1`, this is
  /// a kernel for whole lines, even if the flags have `PASS_PREFETCH` too.
  /// @tparam D          forward or backward
  /// @param flags       the flags of the pass
  /// @param ido         the vectors in a row, always 1
  /// @param l1          the number of blocks
  /// @param cc, ch      the input and the output
  template <Direction D>
  static ALWAYS_INLINE(void) call(int flags, [[maybe_unused]] int ido, int l1,
                                  const Vec* RESTRICT cc, Vec* RESTRICT ch, const Scalar* /* wa */)
  {
    assert(ido == 1);
    if constexpr (D == PFFFT_FORWARD) {
      if constexpr (lines != 0)
        if ((flags & lines) && l1 % 2 == 0) return radf8_lines(l1, cc, ch);
      radf8(l1, cc, ch);
    } else {
      if constexpr (lines != 0)
        if ((flags & lines) && l1 % 2 == 0) return radb8_lines(l1, cc, ch);
      with_flags<L, 0, PASS_PREFETCH>(flags,
                                      [&](auto F) ALWAYS_INLINE_LAMBDA { radb8<F>(l1, cc, ch); });
    }
  }
};

/**
The real pass of radix 6, only for `ido` = 1.

The factor 6 takes the place of a 2 and a 3 if the transform is small (`radix6_max` in
`factors.hpp`). The legs are stored as for radix 8. Block k has six vectors and starts at `ch+6*k`
in the forward pass and at `cc+6*k` in the backward pass:

    X_0, re X_1, im X_1, re X_2, im X_2, X_3

The kernels are `radf6()`, which uses no flags, and `radb6<F>()`, where F is 0 or `PASS_PREFETCH`.
Only the backward pass has prefetches, for the same reason as with radix 8. As there, the backward
pass does not divide, and takes X_1 and X_2 twice.

2 and 3 have no common factor. So the DFT of length 6 consists of DFTs of length 2 and 3 without
twiddles between them. `radix_complex_8_6.hpp` explains this method. Here, with j1, k1 = 0 or 1 and
j2, k2 = 0, 1 or 2, the indices are

    input    (3*j1 + 2*j2) mod 6    the pairs (x_0, x_3), (x_2, x_5), (x_4, x_1)
    output   (3*k1 + 4*k2) mod 6    X_0, X_4, X_2 and X_3, X_1, X_5

The forward pass computes the sum and the difference of each pair. The DFT of the three sums gives
X_0, X_4 and X_2. The DFT of the three differences gives X_3, X_1 and X_5. X_4 is the conjugate of
X_2, and X_5 that of X_1. The pass stores only X_0 to X_3.

Each direction takes 12 additions, 2 multiply-adds and 2 multiplications. A DFT that starts with the
sums and differences of x_j and x_(6-j) costs the same. The usual split of Cooley and Tukey into 2
and 3 would cost more, because it needs twiddles between the two steps.

@tparam L  the layout
*/
template <class L> struct RealPass<L, 6>
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// The loop over the blocks of the forward pass.
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  static ALWAYS_INLINE(void) bodyf(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    static const Scalar taur   = Scalar(-0.5);                    // cos(2*pi/3)
    static const Scalar taui   = Scalar(0.86602540378443864676);  // sin(2*pi/3) = sqrt(3)/2
    const Vec* RESTRICT cc_end = cc + l1;
    while (cc < cc_end) {
      const Reg x0 = cc[0], x1 = cc[1 * l1], x2 = cc[2 * l1];
      const Reg x3 = cc[3 * l1], x4 = cc[4 * l1], x5 = cc[5 * l1];
      // the DFTs of length 2: the sums and the differences of the pairs
      const Reg u0 = VADD(x0, x3), u1 = VADD(x2, x5), u2 = VADD(x4, x1);
      const Reg v0 = VSUB(x0, x3), v1 = VSUB(x2, x5), v2 = VSUB(x4, x1);
      // the DFTs of length 3: u gives X_0 and X_2, v gives X_3 and X_1
      const Reg su = VADD(u1, u2), sv = VADD(v1, v2);
      ch[0]  = VADD(u0, su);               // X_0
      ch[1]  = SVMADD(taur, sv, v0);       // re X_1
      ch[2]  = SVMUL(taui, VSUB(v2, v1));  // im X_1
      ch[3]  = SVMADD(taur, su, u0);       // re X_2
      ch[4]  = SVMUL(taui, VSUB(u1, u2));  // im X_2
      ch[5]  = VADD(v0, sv);               // X_3
      cc    += 1;
      ch    += 6;
    }
  }

  /// The kernel for the forward transform.
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  static NEVER_INLINE(void) radf6(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyf(l1, cc, ch);
  }

  /// The loop over the blocks of the backward pass.
  /// @tparam F      the flags. Only `PASS_PREFETCH` has an effect.
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  template <int F>
  static ALWAYS_INLINE(void) bodyb(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    static const Scalar two    = 2;
    static const Scalar sqrt3  = Scalar(1.7320508075688772935);  // 2*sin(2*pi/3) = sqrt(3)
    Vec* RESTRICT       ch_end = ch + l1;
    while (ch < ch_end) {
      if (F & PASS_PREFETCH) prefetch_rows<L, 6>(ch, l1);
      const Reg x0 = cc[0], r1 = cc[1], i1 = cc[2];
      const Reg r2 = cc[3], i2 = cc[4], x3 = cc[5];
      // x0 and x3 have X_0 and X_3, r1 + i*i1 is X_1, and r2 + i*i2 is X_2. The DFTs of length 3
      // come first: X_0, X_4 and X_2 give u, and X_3, X_1 and X_5 give v. The sums and the
      // differences of u and v are then the pairs of the legs.
      const Reg u0 = SVMADD(two, r2, x0), a = VSUB(x0, r2), b = SVMUL(sqrt3, i2);
      const Reg v0 = SVMADD(two, r1, x3), c = VSUB(x3, r1), d = SVMUL(sqrt3, i1);
      const Reg u1 = VADD(a, b), u2 = VSUB(a, b);
      const Reg v1 = VSUB(c, d), v2 = VADD(c, d);
      ch[0 * l1]  = VADD(u0, v0);
      ch[3 * l1]  = VSUB(u0, v0);
      ch[2 * l1]  = VADD(u1, v1);
      ch[5 * l1]  = VSUB(u1, v1);
      ch[4 * l1]  = VADD(u2, v2);
      ch[1 * l1]  = VSUB(u2, v2);
      cc         += 6;
      ch         += 1;
    }
  }

  /// The kernel for the backward transform.
  /// @tparam F      the flags: 0 or `PASS_PREFETCH`
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  template <int F>
  static NEVER_INLINE(void) radb6(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyb<F>(l1, cc, ch);
  }

  /// Runs the pass, with the kernel for its flags.
  /// @tparam D          forward or backward
  /// @param flags       the flags of the pass
  /// @param ido         the vectors in a row, always 1
  /// @param l1          the number of blocks
  /// @param cc, ch      the input and the output
  template <Direction D>
  static ALWAYS_INLINE(void) call(int flags, [[maybe_unused]] int ido, int l1,
                                  const Vec* RESTRICT cc, Vec* RESTRICT ch, const Scalar* /* wa */)
  {
    assert(ido == 1);
    if constexpr (D == PFFFT_FORWARD) radf6(l1, cc, ch);
    else
      with_flags<L, 0, PASS_PREFETCH>(flags,
                                      [&](auto F) ALWAYS_INLINE_LAMBDA { radb6<F>(l1, cc, ch); });
  }
};
}  // namespace

#endif  // PFFFT_FFT_PASSES_RADIX_REAL_5_8_6_HPP
