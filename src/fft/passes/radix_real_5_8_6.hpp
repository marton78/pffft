/* The real passes of radix 5, 8 and 6: RealPass<L, 5>, RealPass<L, 8> and RealPass<L, 6>.

   Contract: As for RealPass<L, 3> (radix_real_2_3.hpp). The passes of radix 8 and 6 have no
   twiddles: they run only where ido is 1.

   License: see pffft_priv_impl.hpp. */

#ifndef PFFFT_FFT_PASSES_RADIX_REAL_5_8_6_HPP
#define PFFFT_FFT_PASSES_RADIX_REAL_5_8_6_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../math_constants.hpp"
#include "pass_policy.hpp"
#include "radix.hpp"

#include <cassert>

namespace {
/*
  The real radix-5 passes, forward and backward, a template of the layout
  L, as RealPass<L, 3>: bodyf and bodyb with their i-loops rowsf and rowsb, the
  kernels radf5<F> and radb5<F> that a pass calls, and forward() and backward(),
  which pick them.
*/
template <class L> struct RealPass<L, 5>
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the constants of the butterflies: cos(2*pi/5) = (sqrt(5)-1)/4, sin(2*pi/5),
     cos(4*pi/5) = -(sqrt(5)+1)/4 and sin(4*pi/5) */
  static constexpr Scalar tr11       = (Scalar) 0.30901699437494742410;
  static constexpr Scalar ti11       = (Scalar) 0.95105651629515357212;
  static constexpr Scalar minus_ti11 = -ti11;
  static constexpr Scalar tr12       = (Scalar) -0.80901699437494742410;
  static constexpr Scalar ti12       = (Scalar) 0.58778525229247312917;

  template <int F, bool Even>
  static ALWAYS_INLINE(void) rowsf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4)
  {
    for (int k = 0; k < l1; ++k) {
      /* row k of the legs 0 to 4 */
      const Vec* cc0 = cc + k * ido;
      const Vec* cc1 = cc0 + l1 * ido;
      const Vec* cc2 = cc1 + l1 * ido;
      const Vec* cc3 = cc2 + l1 * ido;
      const Vec* cc4 = cc3 + l1 * ido;
      /* the rows 0 to 4 of the block */
      Vec* ch0 = ch + 5 * k * ido;
      Vec* ch1 = ch0 + ido;
      Vec* ch2 = ch1 + ido;
      Vec* ch3 = ch2 + ido;
      Vec* ch4 = ch3 + ido;
      for (int i = 2; i < ido; i += 2) {
        const int ic = ido - i;
        /* the pair (i-1, i) of the legs and of the rows 0, 2 and 4 of the block */
        const Vec* x0 = cc0 + i - 1;
        const Vec* x1 = cc1 + i - 1;
        const Vec* x2 = cc2 + i - 1;
        const Vec* x3 = cc3 + i - 1;
        const Vec* x4 = cc4 + i - 1;
        Vec*       y0 = ch0 + i - 1;
        Vec*       y2 = ch2 + i - 1;
        Vec*       y4 = ch4 + i - 1;
        /* the mirrored pair (ic-1, ic) of the rows 1 and 3 of the block */
        Vec* y1 = ch1 + ic - 1;
        Vec* y3 = ch3 + ic - 1;
        if (F & PF_ALL) {
          prefetch<L, +1>(ch0 + i - 1, ch2 + i - 1, ch4 + i - 1);
          prefetch<L, -1>(ch1 + ic - 1, ch3 + ic - 1);
        }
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
        /* the Nyquist terms x_j (see RealPass<L, 3>): with
           W = exp(-i*pi/5), X0 = sum_j x_j W^j and X1 = sum_j x_j W^(3j) are
             Re X0 = x0 - cos(pi/5) (x4 - x1) + cos(2*pi/5) (x2 - x3),
             Im X0 = -sin(pi/5) (x1 + x4) - sin(2*pi/5) (x2 + x3),
             Re X1 = x0 + cos(2*pi/5) (x4 - x1) - cos(pi/5) (x2 - x3),
             Im X1 = sin(pi/5) (x2 + x3) - sin(2*pi/5) (x1 + x4),
           and X2 = x0 - x1 + x2 - x3 + x4. cos(pi/5) = -tr12, sin(pi/5) = ti12. */
        const Reg n0 = cc0[ido - 1];
        const Reg a  = VSUB(cc4[ido - 1], cc1[ido - 1]); /* x4 - x1 */
        const Reg b  = VSUB(cc2[ido - 1], cc3[ido - 1]); /* x2 - x3 */
        const Reg c  = VADD(cc1[ido - 1], cc4[ido - 1]); /* x1 + x4 */
        const Reg d  = VADD(cc2[ido - 1], cc3[ido - 1]); /* x2 + x3 */
        ch0[ido - 1] = VADD(n0, SVMADD(tr12, a, SVMUL(tr11, b)));
        ch1[0]       = SVNMADD(ti12, c, SVMUL(minus_ti11, d));
        ch2[ido - 1] = VADD(n0, SVMADD(tr11, a, SVMUL(tr12, b)));
        ch3[0]       = SVNMADD(ti11, c, SVMUL(ti12, d));
        ch4[ido - 1] = VADD(n0, VADD(a, b));
      }
    }
  }

  template <int F>
  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4)
  {
    const int l1ido = l1 * ido;
    Vec*      block = ch;
    for (int k = 0; k < l1ido; k += ido, block += 5 * ido) {
      const Vec* leg0 = cc + k;
      const Reg  x0 = leg0[0], x1 = leg0[l1ido], x2 = leg0[2 * l1ido];
      const Reg  x3 = leg0[3 * l1ido], x4 = leg0[4 * l1ido];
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

  template <int F, bool Even>
  static ALWAYS_INLINE(void) rowsb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4)
  {
    for (int k = 0; k < l1; ++k) {
      /* the rows 0 to 4 of the block */
      const Vec* cc0 = cc + 5 * k * ido;
      const Vec* cc1 = cc0 + ido;
      const Vec* cc2 = cc1 + ido;
      const Vec* cc3 = cc2 + ido;
      const Vec* cc4 = cc3 + ido;
      /* row k of the legs 0 to 4 */
      Vec* ch0 = ch + k * ido;
      Vec* ch1 = ch0 + l1 * ido;
      Vec* ch2 = ch1 + l1 * ido;
      Vec* ch3 = ch2 + l1 * ido;
      Vec* ch4 = ch3 + l1 * ido;
      for (int i = 2; i < ido; i += 2) {
        const int ic = ido - i;
        /* the pair (i-1, i) of the rows 0, 2 and 4 of the block and of the legs */
        const Vec* x0 = cc0 + i - 1;
        const Vec* x2 = cc2 + i - 1;
        const Vec* x4 = cc4 + i - 1;
        Vec*       y0 = ch0 + i - 1;
        Vec*       y1 = ch1 + i - 1;
        Vec*       y2 = ch2 + i - 1;
        Vec*       y3 = ch3 + i - 1;
        Vec*       y4 = ch4 + i - 1;
        /* the mirrored pair (ic-1, ic) of the rows 1 and 3 of the block */
        const Vec* x1 = cc1 + ic - 1;
        const Vec* x3 = cc3 + ic - 1;
        if (F & PF_ALL)
          prefetch<L, +1>(ch0 + i - 1, ch1 + i - 1, ch2 + i - 1, ch3 + i - 1, ch4 + i - 1);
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
        /* the Nyquist terms, from X0, X1 and X2 (see RealPass<L, 3>):
             x0 = 2 Re X0 + 2 Re X1 + X2,
             x1, x4 = -+(X2 - 2 cos(pi/5) Re X0 + 2 cos(2*pi/5) Re X1)
                      - 2 sin(pi/5) Im X0 - 2 sin(2*pi/5) Im X1,
             x2, x3 = +-(X2 + 2 cos(2*pi/5) Re X0 - 2 cos(pi/5) Re X1)
                      - 2 sin(2*pi/5) Im X0 + 2 sin(pi/5) Im X1 */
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

  template <int F>
  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4)
  {
    const int  l1ido = l1 * ido;
    const Vec* block = cc;
    for (int k = 0; k < l1ido; k += ido, block += 5 * ido) {
      Vec*      leg0  = ch + k;
      const Reg x0    = block[0];
      const Reg ti4   = VADD(block[2 * ido], block[2 * ido]);
      const Reg ti3   = VADD(block[4 * ido], block[4 * ido]);
      const Reg tr1   = VADD(block[2 * ido - 1], block[2 * ido - 1]);
      const Reg tr2   = VADD(block[4 * ido - 1], block[4 * ido - 1]);
      leg0[0]         = VADD(x0, VADD(tr1, tr2));
      const Reg cr1   = VADD(x0, SVMADD(tr11, tr1, SVMUL(tr12, tr2)));
      const Reg cr2   = VADD(x0, SVMADD(tr12, tr1, SVMUL(tr11, tr2)));
      const Reg ci4   = SVMADD(ti11, ti4, SVMUL(ti12, ti3));
      const Reg ci3   = SVNMADD(ti11, ti3, SVMUL(ti12, ti4));
      leg0[l1ido]     = VSUB(cr1, ci4);
      leg0[2 * l1ido] = VSUB(cr2, ci3);
      leg0[3 * l1ido] = VADD(cr2, ci3);
      leg0[4 * l1ido] = VADD(cr1, ci4);
    }
    if (ido == 1) return;
    if (ido & 1) {
      rowsb<F, false>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    } else {
      rowsb<F, true>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    }
  }

  template <int F>
  static NEVER_INLINE(void) radf5(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar* wa4)
  {
    bodyf<F>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
  }
  template <int F>
  static NEVER_INLINE(void) radb5(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar* wa4)
  {
    bodyb<F>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
  }

  /* the kernel for the flags pf of the pass */
  static ALWAYS_INLINE(void) forward(int pf, int ido, int l1, const Vec* RESTRICT cc,
                                     Vec* RESTRICT ch, const Scalar* wa)
  {
    with_flags<L, 0, PF_ALL>(pf, [&](auto flags) ALWAYS_INLINE_LAMBDA {
      radf5<flags>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido, wa + 3 * ido);
    });
  }
  static ALWAYS_INLINE(void) backward(int pf, int ido, int l1, const Vec* RESTRICT cc,
                                      Vec* RESTRICT ch, const Scalar* wa)
  {
    with_flags<L, 0, PF_ALL>(pf, [&](auto flags) ALWAYS_INLINE_LAMBDA {
      radb5<flags>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido, wa + 3 * ido);
    });
  }
};

/*
  Real radix-8 passes, forward and backward, only for ido == 1.

  factorize_real puts a factor 8 only last, in place of the lone 2 and a 4.
  That factor's pass is the first of rfftf1_ps and the last of rfftb1_ps,
  where ido == 1, so it takes no twiddles: one pass fewer over the data,
  and the radix-2 pass that goes away is the one with the largest ido,
  with twiddles. For each k, the 8 legs are the real vectors cc[k + j*l1]
  (forward input, backward output), and the half-complex block
  X0, Re X1, Im X1, Re X2, Im X2, Re X3, Im X3, X4 at 8*k (forward
  output, backward input), as radf4 lays out X0, Re X1, Im X1, X2.

  A template of the layout L, as RealPass<L, 3>. The backward pass writes 8 output
  streams (6 with radix 6), l1 vectors apart, which it prefetches on x86 as
  passf8 does (pass_policy.hpp): bodyb is its loop, radb8<F> the kernels
  with the flags F, and backward() picks one. The forward pass writes a single
  stream, 8 (6) vectors per k, and reads the 8 (6), which the hardware
  prefetchers follow, so radf8 is its only kernel, without flags.
*/
template <class L> struct RealPass<L, 8>
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;

  /* The butterflies: firstf from element 0 of the eight legs to a block, firstb from a block to the
     legs. The legs are l1 vectors apart. l1 has the type of the caller's variable: with a
     conversion, Clang makes the loops of the passes longer. */
  template <class Int>
  static ALWAYS_INLINE(void) firstf(const Vec* leg0, Int l1, Vec* block)
  {
    static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2; /* -sin(pi/4) = -1/sqrt(2) */
    const Reg           x0 = leg0[0], x1 = leg0[1 * l1], x2 = leg0[2 * l1], x3 = leg0[3 * l1];
    const Reg           x4 = leg0[4 * l1], x5 = leg0[5 * l1], x6 = leg0[6 * l1], x7 = leg0[7 * l1];
    /* the even outputs are the DFT-4 of the sums at stride 4 */
    const Reg a0 = VADD(x0, x4), a1 = VADD(x1, x5), a2 = VADD(x2, x6), a3 = VADD(x3, x7);
    /* the odd ones that of the differences times W8^j */
    const Reg b0 = VSUB(x0, x4), b1 = VSUB(x1, x5), b2 = VSUB(x2, x6), b3 = VSUB(x3, x7);
    const Reg s02 = VADD(a0, a2), s13 = VADD(a1, a3);
    const Reg t1 = SVMUL(minus_hsqt2, VSUB(b3, b1));
    const Reg t2 = SVMUL(minus_hsqt2, VADD(b1, b3));
    block[0]     = VADD(s02, s13); /* X0 */
    block[1]     = VADD(b0, t1);   /* Re X1 */
    block[2]     = VSUB(t2, b2);   /* Im X1 */
    block[3]     = VSUB(a0, a2);   /* Re X2 */
    block[4]     = VSUB(a3, a1);   /* Im X2 */
    block[5]     = VSUB(b0, t1);   /* Re X3 */
    block[6]     = VADD(b2, t2);   /* Im X3 */
    block[7]     = VSUB(s02, s13); /* X4 */
  }
  template <class Int>
  static ALWAYS_INLINE(void) firstb(const Vec* block, Vec* leg0, Int l1)
  {
    static const Scalar two   = 2;
    static const Scalar sqrt2 = (Scalar) M_SQRT2;
    const Reg           x0 = block[0], r1 = block[1], i1 = block[2], r2 = block[3];
    const Reg           i2 = block[4], r3 = block[5], i3 = block[6], x4 = block[7];
    /* x_j = e_j + o_j, x_{j+4} = e_j - o_j: e_j from X0, X2, X4 and
       o_j from X1, X3 */
    const Reg s = VADD(x0, x4), d = VSUB(x0, x4);
    const Reg r2x2 = SVMUL(two, r2), i2x2 = SVMUL(two, i2);
    const Reg e0 = VADD(s, r2x2), e2 = VSUB(s, r2x2);
    const Reg e1 = VSUB(d, i2x2), e3 = VADD(d, i2x2);
    const Reg o0 = SVMUL(two, VADD(r1, r3));
    const Reg o2 = SVMUL(two, VSUB(i3, i1));
    /* p and q come after o0 and o2, and not before them: with SSE2 in double precision, GCC then
       needs the stack less */
    const Reg p = VSUB(r1, r3), q = VADD(i1, i3);
    const Reg o1 = SVMUL(sqrt2, VSUB(p, q));
    const Reg o3 = SVMUL(sqrt2, VADD(p, q)); /* minus o_3 */
    /* The outputs 0, 4, 2, 6 come before the others. Clang computes the sums in the order of the
       stores. In this order, a Cortex-A55 waits less for the results. */
    leg0[0 * l1] = VADD(e0, o0);
    leg0[4 * l1] = VSUB(e0, o0);
    leg0[2 * l1] = VADD(e2, o2);
    leg0[6 * l1] = VSUB(e2, o2);
    leg0[1 * l1] = VADD(e1, o1);
    leg0[5 * l1] = VSUB(e1, o1);
    leg0[3 * l1] = VSUB(e3, o3);
    leg0[7 * l1] = VADD(e3, o3);
  }

  /* PF_LINES, only with eight lanes: the passes load or store both vectors of a line of a leg at
     once. In long transforms with a power of 2 as the length, all eight legs fall into one set of
     the L1 data cache, which has fewer ways. So a line would leave the cache before its second
     vector is used. */
  static constexpr int lines = L::lanes == 8 && L::whole_lines ? PF_LINES : 0;

  static ALWAYS_INLINE(void) bodyf(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    const Vec* RESTRICT cc_end = cc + l1;
    for (; cc < cc_end; cc += 1, ch += 8) firstf(cc, l1, ch);
  }
  static NEVER_INLINE(void) radf8(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyf(l1, cc, ch);
  }
  static NEVER_INLINE(void) radf8_lines(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    for (int k = 0; k < l1; k += 2) {
      Vec even[8], odd[8];
      for (int j = 0; j < 8; ++j) {
        even[j] = cc[k + j * l1];
        odd[j]  = cc[k + j * l1 + 1];
        __asm__("" : : : "memory"); /* keeps the two loads together: GCC would separate them */
      }
      firstf(even, 1, ch + 8 * k);
      firstf(odd, 1, ch + 8 * k + 8);
    }
  }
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

  template <int F>
  static ALWAYS_INLINE(void) bodyb(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    /* With a counter, not with pointers as in radf8. With those and one lane, Clang puts hundreds
       of instructions before the loop, to test whether the outputs overlap. */
    for (int k = 0; k < l1; ++k) {
      if (F & PF_ALL) prefetch_rows<L, 8>(ch + k, l1);
      firstb(cc + 8 * k, ch + k, l1);
    }
  }

  template <int F>
  static NEVER_INLINE(void) radb8(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyb<F>(l1, cc, ch);
  }

  /* the kernel for the pass */
  static ALWAYS_INLINE(void) forward([[maybe_unused]] int pf, [[maybe_unused]] int ido, int l1,
                                     const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                     const Scalar* /* wa */)
  {
    assert(ido == 1);
    if constexpr (lines != 0)
      if ((pf & lines) && l1 % 2 == 0) return radf8_lines(l1, cc, ch);
    radf8(l1, cc, ch);
  }
  /* the kernel for the flags pf of the pass */
  static ALWAYS_INLINE(void) backward(int pf, [[maybe_unused]] int ido, int l1,
                                      const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                      const Scalar* /* wa */)
  {
    assert(ido == 1);
    if constexpr (lines != 0)
      if ((pf & lines) && l1 % 2 == 0) return radb8_lines(l1, cc, ch);
    with_flags<L, 0, PF_ALL>(pf,
                             [&](auto flags) ALWAYS_INLINE_LAMBDA { radb8<flags>(l1, cc, ch); });
  }
};

/*
  Real radix-6 passes, forward and backward, only for ido == 1.

  factorize_real puts a factor 6 only last, in place of the lone 2 and a 3,
  where the transform is small (see there). The layout is that of the 8
  above: legs cc[k + j*l1], half-complex block X0, Re X1, Im X1, Re X2,
  Im X2, X3 at 6*k.

  2 and 3 are coprime, so the 6-point DFT is a 2-point DFT on each of the
  pairs (x0, x3), (x2, x5), (x4, x1) followed by a 3-point DFT on the
  sums and one on the differences, with no twiddles in between (Good-Thomas:
  input index 3*j1 + 2*j2, output index 3*k1 + 4*k2, mod 6). The sums give
  X0, X4, X2 and the differences X3, X1, X5, of which only X0..X3 are
  stored. That is 12 adds, 2 multiply-adds and 2 multiplies each way. The
  direct real 6-point DFT with the symmetric sums x_j +- x_{6-j} costs the
  same; the Cooley-Tukey 2x3 split would add twiddles by W6^j.

  A template of the layout L, as RealPass<L, 8>.
*/
template <class L> struct RealPass<L, 6>
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;

  static ALWAYS_INLINE(void) bodyf(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    static const Scalar taur   = (Scalar) -0.5;                   /* cos(2*pi/3) */
    static const Scalar taui   = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    const Vec* RESTRICT cc_end = cc + l1;
    while (cc < cc_end) {
      const Reg x0 = cc[0], x1 = cc[1 * l1], x2 = cc[2 * l1];
      const Reg x3 = cc[3 * l1], x4 = cc[4 * l1], x5 = cc[5 * l1];
      /* the 2-point DFTs, in Good-Thomas order */
      const Reg u0 = VADD(x0, x3), u1 = VADD(x2, x5), u2 = VADD(x4, x1);
      const Reg v0 = VSUB(x0, x3), v1 = VSUB(x2, x5), v2 = VSUB(x4, x1);
      /* the 3-point DFTs: of u into X0, X4 = conj(X2); of v into X3, X1 */
      const Reg su = VADD(u1, u2), sv = VADD(v1, v2);
      ch[0]  = VADD(u0, su);              /* X0 */
      ch[1]  = SVMADD(taur, sv, v0);      /* Re X1 */
      ch[2]  = SVMUL(taui, VSUB(v2, v1)); /* Im X1 */
      ch[3]  = SVMADD(taur, su, u0);      /* Re X2 */
      ch[4]  = SVMUL(taui, VSUB(u1, u2)); /* Im X2 */
      ch[5]  = VADD(v0, sv);              /* X3 */
      cc    += 1;
      ch    += 6;
    }
  }
  static NEVER_INLINE(void) radf6(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyf(l1, cc, ch);
  }

  template <int F>
  static ALWAYS_INLINE(void) bodyb(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    static const Scalar two    = 2;
    static const Scalar sqrt3  = (Scalar) 1.7320508075688772935; /* 2*sin(2*pi/3) = sqrt(3) */
    Vec* RESTRICT       ch_end = ch + l1;
    while (ch < ch_end) {
      if (F & PF_ALL) prefetch_rows<L, 6>(ch, l1);
      const Reg x0 = cc[0], r1 = cc[1], i1 = cc[2];
      const Reg r2 = cc[3], i2 = cc[4], x3 = cc[5];
      /* the inverse 3-point DFTs, of X0, X4, X2 into u and of X3, X1, X5
         into v, then the 2-point ones into the legs in Good-Thomas order */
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

  template <int F>
  static NEVER_INLINE(void) radb6(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyb<F>(l1, cc, ch);
  }

  /* the kernel for the pass */
  static ALWAYS_INLINE(void) forward(int /* pf */, [[maybe_unused]] int ido, int l1,
                                     const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                     const Scalar* /* wa */)
  {
    assert(ido == 1);
    radf6(l1, cc, ch);
  }
  /* the kernel for the flags pf of the pass */
  static ALWAYS_INLINE(void) backward(int pf, [[maybe_unused]] int ido, int l1,
                                      const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                      const Scalar* /* wa */)
  {
    assert(ido == 1);
    with_flags<L, 0, PF_ALL>(pf,
                             [&](auto flags) ALWAYS_INLINE_LAMBDA { radb6<flags>(l1, cc, ch); });
  }
};
} /* namespace */

#endif /* PFFFT_FFT_PASSES_RADIX_REAL_5_8_6_HPP */
