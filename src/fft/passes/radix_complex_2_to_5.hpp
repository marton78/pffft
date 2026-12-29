// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The complex passes of radix 2, 3, 4 and 5, which have twiddles: CplxPass<L, 2> to
// CplxPass<L, 5>, with their four-lane kernels. The comment of CplxPass<L, 3> explains the
// structure of all pass templates.
//
// Contract: A pass reads l1*p*ido vectors from cc and writes as many to ch, for the radix p.
// The two arrays do not overlap. In the complex passes ido counts vectors, so it is twice the
// number of complex ones. passb4_interleaved is a last pass that writes its output interleaved.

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
// The complex radix-2 pass, forward and backward, a template of the layout L (layout.hpp).
// passf2 is its only kernel, without flags (PASS_PREFETCH, ...). The sign is only a factor of the
// twiddles here, and stays a variable. Transforms with four lanes have no such pass
// (CplxPassRadices).
template <class L> struct CplxPass<L, 2>
{
  static_assert(L::lanes != 4, "with four lanes, an 8 or a 6 takes the 2");

  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  static NEVER_INLINE(void) passf2(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, Scalar sign)
  {
    const int leg_size = l1 * ido;
    if (ido <= 2) {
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

  // the kernel for the pass
  static ALWAYS_INLINE(void) call(int /* flags */, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa, Direction direction)
  {
    passf2(ido, l1, cc, ch, wa, sign_of(direction));
  }
};
}  // namespace

// The radix-3/5 twiddle constants are written as full-precision double literals
// without an 'f' suffix, for the copies whose Scalar is double. In single
// precision the values round to the same floats as literals with the suffix.
//
// ido == 2 is one complex element per row: the driver of the passes counts it
// as ido = 1. It is the last pass of a complex transform whose Ncvec has no
// factor 4, which is only possible with one lane (factorize_complex). The loop
// then runs once per k, with the twiddles 1 and 0 that pass_twiddles
// writes for the first element of each leg.
namespace {
// The complex radix-3 pass, a template of the layout L (layout.hpp):
// body is its loop, a template of the flags F of the pass (PASS_PREFETCH: the
// prefetches) and of the direction of the transform, so that sign*wa[i+1] of
// the twiddles is a negation or nothing. passf3<F>, out of line, is the kernel that a pass calls.
// It takes the sign of the direction at run time, and has both loops, body<F, PFFFT_FORWARD> and
// body<F, PFFFT_BACKWARD>. call() picks passf3<F> for the flags of the pass. The out-of-line
// kernels of a family are named after it, so that the tools that pair functions by name
// (benchmarks/symbols.py) tell the families apart.
template <class L> struct CplxPass<L, 3>
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  // the radix-3 butterfly of body() and SplitTop::bfly3 for one element: its inputs
  // c[j*s], c[j*s + 1] (j = 0..2), its twiddles w1, w2 (re, im); output j to d[j*ds],
  // d[j*ds + 1]. c and d are not RESTRICT, as in CplxPass<L, 5>::bfly.
  template <Direction D>
  static ALWAYS_INLINE(void) bfly(const Vec* c, int s, const Scalar* w1, const Scalar* w2, Vec* d,
                                  int ds)
  {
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

  // the kernel for the flags of the pass
  static ALWAYS_INLINE(void) call(int flags, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa, Direction direction)
  {
    with_flags<L, 0, PASS_PREFETCH>(flags, [&](auto F) ALWAYS_INLINE_LAMBDA {
      passf3<F>(ido, l1, cc, ch, wa, wa + ido, sign_of(direction));
    });
  }
};
}  // namespace

namespace {
// The complex radix-4 pass, a template of the layout L, as CplxPass<L, 3>: body
// picks the loop for the flags F and the length of the pass, passf4<F> is
// the out-of-line kernel, and call() picks the kernel for the pass. The kernels are:
//
//   passf4<0>                                  the plain loop
//   passf4<PASS_PREFETCH>                      with the prefetches (L::prefetch)
//   passf4<PASS_WHOLE_LINES>, + PASS_PREFETCH  whole-line stores (16-byte vectors; lines)
//   passf4<PASS_TWO_ROWS>, + PASS_PREFETCH     the row kernels (L::has_wide)
//   passf4<PASS_RE_IM_4>, + PASS_PREFETCH, + PASS_WHOLE_LINES, + both
//                                              the [re | im] kernels of the last pass
//                                              (ido == 2; L::has_wide)
template <class L> struct CplxPass<L, 4>
{
  using Ops     = Ops_t<L>;
  using Vec     = Vec_t<L>;
  using Reg     = Reg_t<L>;
  using Scalar  = Scalar_t<L>;
  using Wide    = Wide_t<L>;
  using WideVec = WideVec_t<L>;

  // The flag PASS_WHOLE_LINES, if the pass has kernels with whole-line stores. These kernels write
  // two elements per stream at a time, which are four 16-byte vectors. One element of 32-byte
  // vectors is already a whole line, so there the other kernels store whole lines too.
  static constexpr int lines = sizeof(Vec) == 16 ? PASS_WHOLE_LINES : 0;

  // the radix-4 butterfly of body() (and SplitTop::bfly4) for one element:
  // its inputs c[j*s], c[j*s + 1] (j = 0..3), its twiddles w1..w3 (re, im);
  // output j to d[j*ds], d[j*ds + 1], each stored as soon as it is computed
  // (the plain loops store into ch, the whole-line ones into a local block)
  template <Direction D>
  static ALWAYS_INLINE(void) bfly(const Vec* RESTRICT c, int s, const Scalar* w1, const Scalar* w2,
                                  const Scalar* w3, Vec* RESTRICT d, int ds)
  {
    const Reg tr1 = VSUB(c[0], c[2 * s + 0]);
    const Reg tr2 = VADD(c[0], c[2 * s + 0]);
    const Reg ti1 = VSUB(c[1], c[2 * s + 1]);
    const Reg ti2 = VADD(c[1], c[2 * s + 1]);
    const Reg tr4 = VSUB(c[3 * s + 1], c[1 * s + 1]);  // times sign below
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

  // the butterfly of body() with ido == 2 (no twiddles) for the block c:
  // output j to d[j*ds], d[j*ds + 1]
  template <Direction D>
  static ALWAYS_INLINE(void) bfly2(const Vec* RESTRICT c, Vec* RESTRICT d, int ds)
  {
    constexpr int ido = 2;
    const Reg     tr1 = VSUB(c[0], c[2 * ido + 0]);
    const Reg     tr2 = VADD(c[0], c[2 * ido + 0]);
    const Reg     ti1 = VSUB(c[1], c[2 * ido + 1]);
    const Reg     ti2 = VADD(c[1], c[2 * ido + 1]);
    const Reg     ti4 = VSUB(c[1 * ido + 0], c[3 * ido + 0]);  // times sign below
    const Reg     tr4 = VSUB(c[3 * ido + 1], c[1 * ido + 1]);
    const Reg     tr3 = VADD(c[ido + 0], c[3 * ido + 0]);
    const Reg     ti3 = VADD(c[ido + 1], c[3 * ido + 1]);

    d[0]          = VADD(tr2, tr3);
    d[1]          = VADD(ti2, ti3);
    d[ds]         = add_signed<L, D>(tr1, tr4);
    d[ds + 1]     = add_signed<L, D>(ti1, ti4);
    d[2 * ds]     = VSUB(tr2, tr3);
    d[2 * ds + 1] = VSUB(ti2, ti3);
    d[3 * ds]     = sub_signed<L, D>(tr1, tr4);
    d[3 * ds + 1] = sub_signed<L, D>(ti1, ti4);
  }

  // body() with E elements per step: 1, or 2 with PASS_WHOLE_LINES
  // and 16-byte vectors, so that each output stream gets 4 consecutive vectors,
  // a whole 64-byte line, at a time (with 32-byte vectors one element already
  // is one). With ido == 2 the elements are those of E consecutive k.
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
          Reg o[8], q[8];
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

  // body() for ido > 2 and an even l1: the same row of the blocks k and
  // k+1 in each register (see L::has_wide). Input j of element i/2 of block k is
  // cc[i + j*ido], of block k+1 cc[i + (j+4)*ido]; output j goes to
  // ch[i + j*leg_size], of block k+1 to ch[i + j*leg_size + ido]. The loop steps
  // only three input and four output pointers and addresses all sixteen
  // streams from them, so that no address has to be reloaded from the stack.
  template <int F, Direction D>
  static ALWAYS_INLINE(void) rows2(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += 2 * ido, ch += 2 * ido, cc += 8 * ido) {
      // the rows 0, 3 and 6 of the eight of the blocks k and k+1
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
        // as bfly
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

  // the butterfly of ri2 (no twiddles) for the element at c, its four inputs [re | im]:
  // output j to yj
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

  // body() for ido == 2 (no twiddles): each element as [re | im] in one
  // register (see L::has_wide), E of them per step, 1 or 2. 2 is for PASS_WHOLE_LINES: each
  // output stream gets a whole 64-byte line, its two halves stored one after
  // the other, as steps() stores its four vectors.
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

  // The loop of passb4_interleaved: body with ido == 2, PFFFT_BACKWARD and the outputs
  // interleaved. With PASS_WHOLE_LINES (and 16-byte vectors) it takes two elements per
  // step, so that each output stream gets a whole 64-byte line at a time, as
  // steps() stores them. l1 must then be even.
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
      Reg                  o[8];
      [[maybe_unused]] Reg q[8];  // the second element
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

  // The last pass of the backward complex transform (ido == 1, radix 8, 6
  // or 4, as factorize_complex puts them last) with its output interleaved, for
  // cfftb_interleaved_ps: the INTERLEAVE2 sweep after the transform, fused with the
  // pass. The same butterflies, so the same bits. The flags are as for call(); the
  // loops are all in this one kernel.
  static NEVER_INLINE(void) passb4_interleaved(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                               int flags)
  {
    // a step with whole lines takes two blocks
    if (l1 % 2 == 1) flags &= ~PASS_WHOLE_LINES;
    with_flags<L, 0, PASS_RE_IM_4 | lines | PASS_PREFETCH>(
        flags, [&](auto F) ALWAYS_INLINE_LAMBDA { body_interleaved<F>(l1, cc, ch); });
  }

  // the kernel for the flags of the pass:
  // - the [re | im] kernel, if the flags have PASS_RE_IM_4 and ido == 2;
  // - else the row kernel, if the flags have PASS_TWO_ROWS without PASS_WHOLE_LINES and the pass
  //   has two blocks to pair (ido > 2, l1 even);
  // - else the ordinary loop.
  static ALWAYS_INLINE(void) call(int flags, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa, Direction direction)
  {
    const auto kernel = [&](auto F) ALWAYS_INLINE_LAMBDA {
      passf4<F>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido, sign_of(direction));
    };
    if (L::has_wide && ido == 2 && (flags & PASS_RE_IM_4)) {
      with_flags<L, PASS_RE_IM_4, lines | PASS_PREFETCH>(flags, kernel);
    } else if (L::has_wide && (flags & (PASS_TWO_ROWS | PASS_WHOLE_LINES)) == PASS_TWO_ROWS &&
               ido > 2 && l1 % 2 == 0)
    {
      with_flags<L, PASS_TWO_ROWS, PASS_PREFETCH>(flags, kernel);
    } else {
      with_flags<L, 0, lines | PASS_PREFETCH>(flags, kernel);
    }
  }

  // the kernel of the last pass with its output interleaved
  static ALWAYS_INLINE(void) backward_interleaved(int flags, int l1, const Vec* RESTRICT cc,
                                                  Vec* RESTRICT ch)
  {
    passb4_interleaved(l1, cc, ch, flags);
  }
};
}  // namespace

namespace {
// The complex radix-5 pass, forward and backward, a
// template of the layout L, as CplxPass<L, 3>: body is its loop, passf5 the
// out-of-line kernel. There is only that one, so call() ignores the flags.
//
// No prefetches here: single precision loses with them about as much as
// double precision gains (docs/tuning.md).
//
// ido == 2 as for radix 3
template <class L> struct CplxPass<L, 5>
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  static constexpr Scalar sin1 = Scalar(0.95105651629515357212);  // sin(2*pi/5)
  static constexpr Scalar sin2 = Scalar(0.58778525229247312917);  // sin(4*pi/5)

  // the radix-5 butterfly of body() and SplitTop::bfly5 for one element: its inputs
  // c[j*s], c[j*s + 1] (j = 0..4), its twiddles w1..w4 (re, im); output j to d[j*ds],
  // d[j*ds + 1]. c and d are not RESTRICT: with it, GCC for arm64 makes the loop of
  // SplitTop::body longer in double precision. ti11 and ti12 are sign * sin1 and
  // sign * sin2. body() computes them before its loop: LD_PS1 can need them in memory,
  // and GCC for 32-bit Arm stores them for each element if they are variables of bfly.
  template <Direction D>
  static ALWAYS_INLINE(void) bfly(const Vec* c, int s, const Scalar* w1, const Scalar* w2,
                                  const Scalar* w3, const Scalar* w4, const Scalar& ti11,
                                  const Scalar& ti12, Vec* d, int ds)
  {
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

  // the kernel for the pass
  static ALWAYS_INLINE(void) call(int /* flags */, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa, Direction direction)
  {
    passf5(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido, wa + 3 * ido, sign_of(direction));
  }
};
}  // namespace

#endif  // PFFFT_FFT_PASSES_RADIX_COMPLEX_2_TO_5_HPP
