// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The real pass of radix 4: RealPass<L, 4>.
//
// Contract: As for RealPass<L, 3> (radix_real_2_3.hpp).

#ifndef PFFFT_FFT_PASSES_RADIX_REAL_4_HPP
#define PFFFT_FFT_PASSES_RADIX_REAL_4_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "../math_constants.hpp"
#include "butterflies.hpp"
#include "pass_policy.hpp"
#include "radix.hpp"

#include <cstddef>

// radf4 and radb4 with an even ido, one block k at a time.
//
// FFTPACK's radf4/radb4 loop over k three times: for i = 0, for the pairs
// (i-1, i) and, with ido even, for the last element. Each loop walks the
// whole arrays, so where a row is short, the pass reads and writes them
// two or three times: three times at ido = 4, 1.5 times at ido = 16 (f32).
// rowsf and rowsb do the three parts for block k before those for
// block k+1, with the same arithmetic, so the results are the same bits. Where the rows
// are long, the edge loops touch few lines, so bodyf and bodyb take these loops
// for rows of up to row_max_bytes.
//
// On 64-bit Arm, the input of the pass must also have block_loop_min_bytes or
// more. This is the size of the L1 data cache of most of these cores. Within
// that cache, these loops make many transforms slower. docs/tuning.md has the
// measurements of both limits.
//
// With PASS_WHOLE_LINES the limits do not count: the pass takes these loops for every
// even ido.

namespace {
// The real radix-4 passes, forward and backward, a template of the layout
// L, as RealPass<L, 3>: bodyf and bodyb pick the loop for the flags of the pass,
// radf4<F> and radb4<F> are the out-of-line kernels, which inline them with
// the flags F, and call() picks the kernel for the pass. The
// kernels are:
//
//   <0>                                  the plain loops, or for short rows the ones block by
//                                        block (rowsf, rowsb; see bodyf)
//   <PASS_PREFETCH>                      with the prefetches (L::prefetch)
//   <PASS_WHOLE_LINES>, + PASS_PREFETCH  whole-line stores (L::whole_lines)
//   <PASS_TWO_ROWS>, + PASS_PREFETCH     two rows per register (rows2f, rows2b; L::has_wide
//                                        and wide_real_rows)
//
// In the always-inline functions here, flags and lines are arguments, not template
// parameters as in the other passes. Their callers pass constants. With
// template parameters, Clang changes the whole-line loops of radb4 on x86-64:
// the loop for ido == 4 gets longer and uses the stack more, and the loop for
// longer rows gets shorter.
template <class L> struct RealPass<L, 4>
{
  using Ops     = Ops_t<L>;
  using Vec     = Vec_t<L>;
  using Reg     = Reg_t<L>;
  using Scalar  = Scalar_t<L>;
  using Wide    = Wide_t<L>;
  using WideVec = WideVec_t<L>;
  // the vectors of a 64-byte line, 4 or 2 where the layout has PASS_WHOLE_LINES
  static constexpr int per_line = 64 / sizeof(Vec);
  // whether the row kernels are built
  static constexpr bool wide_rows = L::has_wide && wide_real_rows;
  // bodyf and bodyb take the loop block by block for an even ido, if a row has at
  // most row_max_bytes and the input of the pass at least block_loop_min_bytes
  // (the comment above says why). Each of them has this test in its own `if`:
  // Clang compiles the passes to larger code if an inline function returns the
  // answer.
  static constexpr size_t row_max_bytes        = 2048;
  static constexpr size_t block_loop_min_bytes = arm64_target ? 64 * 1024 : 0;

  // The butterflies of the elements at the ends of the rows, which are not in a pair. firstf and
  // firstb are for element 0 of the legs, lastf and lastb for element ido-1, with ido even. The
  // input j is xj, the output j is yj. The versions with leg0 and block do the loads and the
  // stores too.

  // The four elements of the block: j = 0 and 2 are the first elements of the rows 0 and 2, j = 1
  // and 3 the last elements of the rows 1 and 3. leg_size is a ptrdiff_t because split.hpp has this
  // distance as a size_t.
  static ALWAYS_INLINE(void) firstf(Reg x0, Reg x1, Reg x2, Reg x3, Reg& y0, Reg& y1, Reg& y2,
                                    Reg& y3)
  {
    const Reg tr1 = VADD(x1, x3);
    const Reg tr2 = VADD(x0, x2);
    y1            = VSUB(x0, x2);
    y2            = VSUB(x3, x1);
    y0            = VADD(tr1, tr2);
    y3            = VSUB(tr2, tr1);
  }

  static ALWAYS_INLINE(void) firstf(const Vec* leg0, ptrdiff_t leg_size, Vec* block, int ido)
  {
    Reg y0, y1, y2, y3;
    firstf(leg0[0], leg0[leg_size], leg0[2 * leg_size], leg0[3 * leg_size], y0, y1, y2, y3);
    block[0]           = y0;
    block[2 * ido - 1] = y1;
    block[2 * ido]     = y2;
    block[4 * ido - 1] = y3;
  }

  // The four elements of the block: j = 0 and 2 are the last elements of the rows 0 and 2, j = 1
  // and 3 the first elements of the rows 1 and 3.
  static ALWAYS_INLINE(void) lastf(Reg x0, Reg x1, Reg x2, Reg x3, Reg& y0, Reg& y1, Reg& y2,
                                   Reg& y3)
  {
    static const Scalar minus_hsqt2 = Scalar(-M_SQRT1_2);  // -sin(pi/4) = -1/sqrt(2)
    const Reg           ti1         = SVMUL(minus_hsqt2, VADD(x1, x3));
    const Reg           tr1         = SVMUL(minus_hsqt2, VSUB(x3, x1));
    y0                              = VADD(tr1, x0);
    y2                              = VSUB(x0, tr1);
    y1                              = VSUB(ti1, x2);
    y3                              = VADD(ti1, x2);
  }

  static ALWAYS_INLINE(void) lastf(const Vec* leg0, int leg_size, Vec* block, int ido)
  {
    Reg        y0, y1, y2, y3;
    const Vec* last = leg0 + ido - 1;
    lastf(last[0], last[leg_size], last[2 * leg_size], last[3 * leg_size], y0, y1, y2, y3);
    block[ido - 1]     = y0;
    block[ido]         = y1;
    block[3 * ido - 1] = y2;
    block[3 * ido]     = y3;
  }

  static ALWAYS_INLINE(void) firstb(Reg x0, Reg x1, Reg x2, Reg x3, Reg& y0, Reg& y1, Reg& y2,
                                    Reg& y3)
  {
    static const Scalar two = 2;
    const Reg           tr3 = SVMUL(two, x1);
    const Reg           tr2 = VADD(x0, x3);
    const Reg           tr1 = VSUB(x0, x3);
    const Reg           tr4 = SVMUL(two, x2);
    y0                      = VADD(tr2, tr3);
    y2                      = VSUB(tr2, tr3);
    y1                      = VSUB(tr1, tr4);
    y3                      = VADD(tr1, tr4);
  }

  static ALWAYS_INLINE(void) firstb(const Vec* block, int ido, Vec* leg0, ptrdiff_t leg_size)
  {
    Reg y0, y1, y2, y3;
    firstb(block[0], block[2 * ido - 1], block[2 * ido], block[4 * ido - 1], y0, y1, y2, y3);
    leg0[0]            = y0;
    leg0[leg_size]     = y1;
    leg0[2 * leg_size] = y2;
    leg0[3 * leg_size] = y3;
  }

  static ALWAYS_INLINE(void) lastb(Reg x0, Reg x1, Reg x2, Reg x3, Reg& y0, Reg& y1, Reg& y2,
                                   Reg& y3)
  {
    static const Scalar minus_sqrt2 = Scalar(-M_SQRT2);  // -2*sin(pi/4) = -sqrt(2)
    const Reg           tr1         = VSUB(x0, x2);
    const Reg           tr2         = VADD(x0, x2);
    const Reg           ti1         = VADD(x3, x1);
    const Reg           ti2         = VSUB(x3, x1);
    y0                              = VADD(tr2, tr2);
    y1                              = SVMUL(minus_sqrt2, VSUB(ti1, tr1));
    y2                              = VADD(ti2, ti2);
    y3                              = SVMUL(minus_sqrt2, VADD(ti1, tr1));
  }

  static ALWAYS_INLINE(void) lastb(const Vec* block, int ido, Vec* leg0, int leg_size)
  {
    Reg y0, y1, y2, y3;
    lastb(block[ido - 1], block[ido], block[3 * ido - 1], block[3 * ido], y0, y1, y2, y3);
    Vec* last          = leg0 + ido - 1;
    last[0]            = y0;
    last[leg_size]     = y1;
    last[2 * leg_size] = y2;
    last[3 * leg_size] = y3;
  }

  // the butterfly of radf4 for the pair at x of leg 0; the other legs follow at a distance of s.
  // w1 to w3 are the twiddles (re, im) of the pair. y0 and y2 are the pairs of the rows 0 and 2 of
  // the block, y1 and y3 the mirrored pairs of the rows 1 and 3. Each output is stored as soon as
  // it is computed: by bodyf into ch, by rowsf into a local array o, with row j at o + 2*j.
  static ALWAYS_INLINE(void) bflyf(const Vec* RESTRICT x, int s, const Scalar* RESTRICT w1,
                                   const Scalar* RESTRICT w2, const Scalar* RESTRICT w3,
                                   Vec* RESTRICT y0, Vec* RESTRICT y1, Vec* RESTRICT y2,
                                   Vec* RESTRICT y3)
  {
    Reg cr1 = x[s], ci1 = x[s + 1];
    VCPLXMULCONJ(cr1, ci1, LD_PS1(w1[0]), LD_PS1(w1[1]));
    Reg cr2 = x[2 * s], ci2 = x[2 * s + 1];
    VCPLXMULCONJ(cr2, ci2, LD_PS1(w2[0]), LD_PS1(w2[1]));
    Reg cr3 = x[3 * s], ci3 = x[3 * s + 1];
    VCPLXMULCONJ(cr3, ci3, LD_PS1(w3[0]), LD_PS1(w3[1]));
    const Reg tr1 = VADD(cr1, cr3);
    const Reg tr4 = VSUB(cr3, cr1);
    const Reg tr2 = VADD(x[0], cr2);
    const Reg tr3 = VSUB(x[0], cr2);
    y0[0]         = VADD(tr1, tr2);
    y3[0]         = VSUB(tr2, tr1);
    const Reg ti1 = VADD(ci1, ci3);
    const Reg ti4 = VSUB(ci1, ci3);
    y2[0]         = VADD(ti4, tr3);
    y1[0]         = VSUB(tr3, ti4);
    const Reg ti2 = VADD(x[1], ci2);
    const Reg ti3 = VSUB(x[1], ci2);
    y0[1]         = VADD(ti1, ti2);
    y3[1]         = VSUB(ti1, ti2);
    y2[1]         = VADD(tr4, ti3);
    y1[1]         = VSUB(tr4, ti3);
  }

  // stores a line of 4 or of 2 vectors (per_line)
  static ALWAYS_INLINE(void) store_line(Vec* line, Reg v0, Reg v1, Reg v2, Reg v3)
  {
    line[0] = v0;
    line[1] = v1;
    line[2] = v2;
    line[3] = v3;
  }

  static ALWAYS_INLINE(void) store_line(Vec* line, Reg v0, Reg v1)
  {
    line[0] = v0;
    line[1] = v1;
  }

  // radf4 for an even ido, block by block. The rows ch0 and ch2 of the block
  // fill from the front, ch1 and ch3 (the mirrored pairs) from the back.
  // Without lines, the outputs of each butterfly are stored as they come.
  // With lines, each row is stored in whole 64-byte lines. ido is then a
  // multiple of per_line. A step stores one line per row, from two pairs if a
  // line has 4 vectors, from one pair if it has 2. In the order in which the
  // row is filled, a line starts with the vector carried over from the step
  // before: c0 to c3 for the rows 0 to 3, the first ones from firstf. So the
  // last line ends with e0 to e3 from lastf. The lines are aligned if ch is.
  static ALWAYS_INLINE(void) rowsf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int flags, const bool lines)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += ido) {
      const Vec* RESTRICT leg0 = cc + k;
      Vec* RESTRICT       ch0  = ch + 4 * k;
      Vec* RESTRICT       ch1  = ch0 + ido;
      Vec* RESTRICT       ch2  = ch0 + 2 * ido;
      Vec* RESTRICT       ch3  = ch0 + 3 * ido;
      Reg                 o[8], q[8], c0, c1, c2, c3, e0, e1, e2, e3;
      // The first and the last elements are read from cc: with leg0, Clang keeps more addresses on
      // the stack in the loops of whole lines.
      firstf(cc[k], cc[k + leg_size], cc[k + 2 * leg_size], cc[k + 3 * leg_size], c0, c1, c2, c3);
      if (lines && per_line == 4) {
        // the lines ch0[i-2 .. i+1], ch2[i-2 .. i+1], ch1[ic-2 .. ic+1], ch3[ic-2 .. ic+1]
        // from the pairs i and i+2
        for (int i = 2; i < ido - 2; i += 4) {
          const int ic = ido - i;
          if (flags & PASS_PREFETCH) {
            prefetch<L, +1>(ch0 + i - 2, ch2 + i - 2);
            prefetch<L, -1>(ch1 + ic - 2, ch3 + ic - 2);
          }
          bflyf(leg0 + i - 1, leg_size, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, o, o + 2, o + 4,
                o + 6);
          bflyf(leg0 + i + 1, leg_size, wa1 + i, wa2 + i, wa3 + i, q, q + 2, q + 4, q + 6);
          store_line(ch0 + i - 2, c0, o[0], o[1], q[0]);
          c0 = q[1];
          store_line(ch2 + i - 2, c2, o[4], o[5], q[4]);
          c2 = q[5];
          store_line(ch1 + ic - 2, q[3], o[2], o[3], c1);
          c1 = q[2];
          store_line(ch3 + ic - 2, q[7], o[6], o[7], c3);
          c3 = q[6];
        }
        // the pair i = ido-2 (ic = 2), with the last elements
        bflyf(leg0 + ido - 3, leg_size, wa1 + ido - 4, wa2 + ido - 4, wa3 + ido - 4, o, o + 2,
              o + 4, o + 6);
      } else if (lines) {
        // the lines ch0[i-2 .. i-1], ch2[i-2 .. i-1], ch1[ic .. ic+1], ch3[ic .. ic+1]
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          if (flags & PASS_PREFETCH) {
            prefetch<L, +1>(ch0 + i - 2, ch2 + i - 2);
            prefetch<L, -1>(ch1 + ic, ch3 + ic);
          }
          bflyf(leg0 + i - 1, leg_size, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, o, o + 2, o + 4,
                o + 6);
          store_line(ch0 + i - 2, c0, o[0]);
          c0 = o[1];
          store_line(ch2 + i - 2, c2, o[4]);
          c2 = o[5];
          store_line(ch1 + ic, o[3], c1);
          c1 = o[2];
          store_line(ch3 + ic, o[7], c3);
          c3 = o[6];
        }
      } else {
        ch0[0]       = c0;
        ch2[0]       = c2;
        ch1[ido - 1] = c1;
        ch3[ido - 1] = c3;
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          if (flags & PASS_PREFETCH) {
            prefetch<L, +1>(ch0 + i - 1, ch2 + i - 1);
            prefetch<L, -1>(ch1 + ic - 1, ch3 + ic - 1);
          }
          bflyf(leg0 + i - 1, leg_size, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, o, o + 2, o + 4,
                o + 6);
          ch0[i - 1]  = o[0];
          ch3[ic - 1] = o[6];
          ch2[i - 1]  = o[4];
          ch1[ic - 1] = o[2];
          ch0[i]      = o[1];
          ch3[ic]     = o[7];
          ch2[i]      = o[5];
          ch1[ic]     = o[3];
        }
      }
      lastf(cc[ido - 1 + k], cc[ido - 1 + k + leg_size], cc[ido - 1 + k + 2 * leg_size],
            cc[ido - 1 + k + 3 * leg_size], e0, e1, e2, e3);
      if (lines && per_line == 4) {
        store_line(ch0 + ido - 4, c0, o[0], o[1], e0);
        store_line(ch2 + ido - 4, c2, o[4], o[5], e2);
        store_line(ch1, e1, o[2], o[3], c1);
        store_line(ch3, e3, o[6], o[7], c3);
      } else if (lines) {
        store_line(ch0 + ido - 2, c0, e0);
        store_line(ch2 + ido - 2, c2, e2);
        store_line(ch1, e1, c1);
        store_line(ch3, e3, c3);
      } else {
        ch0[ido - 1] = e0;
        ch2[ido - 1] = e2;
        ch1[0]       = e1;
        ch3[0]       = e3;
      }
    }
  }

  // bodyf for an even ido > 2 and an even l1: the blocks k and k+1 at a time,
  // the pairs of both in each register (see L::has_wide), the first and the last
  // elements four-lane. For block k+1, the inputs lie ido vectors and the
  // outputs 4*ido vectors after those for block k.
  static ALWAYS_INLINE(void) rows2f(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                    const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                    const Scalar* RESTRICT wa3, const int flags)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += 2 * ido) {
      const Vec*    leg0  = cc + k;
      Vec* RESTRICT block = ch + 4 * k;
      // the pairs of the legs 0 and 2; those of the legs 1 and 3 are leg_size after them
      const Vec *x0 = leg0 + 1, *x2 = x0 + 2 * leg_size;
      // the pairs of the rows 0 and 2 and the mirrored pairs of the rows 1 and 3
      Vec *y0 = block + 1, *y2 = block + 2 * ido + 1;
      Vec *y1 = block + 2 * ido - 3, *y3 = block + 4 * ido - 3;
      firstf(leg0, leg_size, block, ido);
      firstf(leg0 + ido, leg_size, block + 4 * ido, ido);
      for (int i = 2; i < ido; i += 2, x0 += 2, x2 += 2, y0 += 2, y2 += 2, y1 -= 2, y3 -= 2) {
        if (flags & PASS_PREFETCH) {
          prefetch<L, +1>(y0, y0 + 4 * ido, y2, y2 + 4 * ido);
          prefetch<L, -1>(y1, y1 + 4 * ido, y3, y3 + 4 * ido);
        }
        // bflyf
        WideVec cr1 = Wide::load2(x0 + leg_size, x0 + leg_size + ido);
        WideVec ci1 = Wide::load2(x0 + leg_size + 1, x0 + leg_size + ido + 1);
        wide_cplxmulconj<L>(cr1, ci1, wa1 + i - 2);
        WideVec cr2 = Wide::load2(x2, x2 + ido);
        WideVec ci2 = Wide::load2(x2 + 1, x2 + ido + 1);
        wide_cplxmulconj<L>(cr2, ci2, wa2 + i - 2);
        WideVec cr3 = Wide::load2(x2 + leg_size, x2 + leg_size + ido);
        WideVec ci3 = Wide::load2(x2 + leg_size + 1, x2 + leg_size + ido + 1);
        wide_cplxmulconj<L>(cr3, ci3, wa3 + i - 2);
        const WideVec xr0 = Wide::load2(x0, x0 + ido);
        const WideVec xi0 = Wide::load2(x0 + 1, x0 + ido + 1);
        const WideVec tr1 = Wide::add(cr1, cr3);
        const WideVec tr4 = Wide::sub(cr3, cr1);
        const WideVec tr2 = Wide::add(xr0, cr2);
        const WideVec tr3 = Wide::sub(xr0, cr2);
        Wide::store2(y0, y0 + 4 * ido, Wide::add(tr1, tr2));
        Wide::store2(y3, y3 + 4 * ido, Wide::sub(tr2, tr1));
        const WideVec ti1 = Wide::add(ci1, ci3);
        const WideVec ti4 = Wide::sub(ci1, ci3);
        Wide::store2(y2, y2 + 4 * ido, Wide::add(ti4, tr3));
        Wide::store2(y1, y1 + 4 * ido, Wide::sub(tr3, ti4));
        const WideVec ti2 = Wide::add(xi0, ci2);
        const WideVec ti3 = Wide::sub(xi0, ci2);
        Wide::store2(y0 + 1, y0 + 4 * ido + 1, Wide::add(ti1, ti2));
        Wide::store2(y3 + 1, y3 + 4 * ido + 1, Wide::sub(ti1, ti2));
        Wide::store2(y2 + 1, y2 + 4 * ido + 1, Wide::add(tr4, ti3));
        Wide::store2(y1 + 1, y1 + 4 * ido + 1, Wide::sub(tr4, ti3));
        keep_pointers(x0, x2, y0, y2, y1, y3);
      }
      lastf(leg0, leg_size, block, ido);
      lastf(leg0 + ido, leg_size, block + 4 * ido, ido);
    }
  }

  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int flags)
  {
    const int leg_size = l1 * ido;
    if constexpr (wide_rows) {
      if (flags & PASS_TWO_ROWS) {
        assume(ido % 2 == 0 && ido > 2 && l1 % 2 == 0);
        rows2f(ido, l1, cc, ch, wa1, wa2, wa3, flags);
        return;
      }
    }
    if (ido % 2 == 0 && (flags & PASS_WHOLE_LINES)) {
      if (ido % per_line == 0) rowsf(ido, l1, cc, ch, wa1, wa2, wa3, flags, true);
      else rowsf(ido, l1, cc, ch, wa1, wa2, wa3, flags, false);
      return;
    }
    if (ido % 2 == 0 && size_t(ido) * sizeof(Vec) <= row_max_bytes &&
        (block_loop_min_bytes == 0 || size_t(4) * l1 * ido * sizeof(Vec) >= block_loop_min_bytes))
    {
      rowsf(ido, l1, cc, ch, wa1, wa2, wa3, flags, false);
      return;
    }
    Vec* block = ch;
    for (int k = 0; k < leg_size; k += ido, block += 4 * ido) firstf(cc + k, leg_size, block, ido);
    if (ido < 2) return;
    if (ido == 3) {
      // one pair per row: i = 2, ic = 1
      for (int k = 0; k < leg_size; k += 3) {
        bflyf(cc + k + 1, leg_size, wa1, wa2, wa3, ch + 4 * k + 1, ch + 4 * k + 3, ch + 4 * k + 7,
              ch + 4 * k + 9);
      }
      return;
    }
    if (ido != 2) {
      for (int k = 0; k < leg_size; k += ido) {
        // the rows 0 to 3 of the block
        Vec* ch0 = ch + 4 * k;
        Vec* ch1 = ch + 4 * k + ido;
        Vec* ch2 = ch + 4 * k + 2 * ido;
        Vec* ch3 = ch + 4 * k + 3 * ido;
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          if (flags & PASS_PREFETCH) {
            prefetch<L, +1>(ch0 + i - 1, ch2 + i - 1);
            prefetch<L, -1>(ch1 + ic - 1, ch3 + ic - 1);
          }
          bflyf(cc + k + i - 1, leg_size, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, ch0 + i - 1,
                ch1 + ic - 1, ch2 + i - 1, ch3 + ic - 1);
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < leg_size; k += ido) lastf(cc + k, leg_size, ch + 4 * k, ido);
  }

  // the butterfly of radb4 for the pair (i-1, i) of the legs: the pair of leg j goes to d[j*ds],
  // d[j*ds + 1], each output as soon as it is computed (into ch, or into a local array o with
  // ds = 2). It takes i and the twiddle arrays, because with pointers to the twiddles of the pair,
  // as bflyf has them, Clang makes the loop of rowsb longer for 64-bit Arm.
  static ALWAYS_INLINE(void) bflyb(const Vec* RESTRICT block, int ido, int i,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, Vec* RESTRICT d, int ds)
  {
    // x0 and x2 are the pairs of the rows 0 and 2. x1 and x3 are the mirrored pairs of the rows 1
    // and 3, counted back from the end of the row. Clang derives the order of the loads and the
    // registers for the addresses from the grouping of these sums. The grouping for 64-bit Arm
    // makes long transforms much faster on a Cortex-A55. On x86 it would make the loop that stores
    // whole lines use the stack more.
    const Vec* x0 = block + i - 1;
    const Vec* x1 = arm64_target ? block + (2 * ido - i) - 1 : block + 2 * ido - (i + 1);
    const Vec* x2 = arm64_target ? block + (2 * ido + i) - 1 : block + 2 * ido + i - 1;
    const Vec* x3 = arm64_target ? block + (4 * ido - i) - 1 : block + 4 * ido - (i + 1);

    const Reg tr1 = VSUB(x0[0], x3[0]);
    const Reg tr2 = VADD(x0[0], x3[0]);
    const Reg ti4 = VSUB(x2[0], x1[0]);
    const Reg tr3 = VADD(x2[0], x1[0]);
    d[0]          = VADD(tr2, tr3);
    Reg       cr2 = VSUB(tr2, tr3);
    const Reg ti3 = VSUB(x2[1], x1[1]);
    const Reg tr4 = VADD(x2[1], x1[1]);
    Reg       cr1 = VSUB(tr1, tr4);
    Reg       cr3 = VADD(tr1, tr4);
    const Reg ti1 = VADD(x0[1], x3[1]);
    const Reg ti2 = VSUB(x0[1], x3[1]);
    d[1]          = VADD(ti2, ti3);
    Reg ci2       = VSUB(ti2, ti3);
    Reg ci1       = VADD(ti1, ti4);
    Reg ci3       = VSUB(ti1, ti4);
    VCPLXMUL(cr1, ci1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
    d[ds]     = cr1;
    d[ds + 1] = ci1;
    VCPLXMUL(cr2, ci2, LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]));
    d[2 * ds]     = cr2;
    d[2 * ds + 1] = ci2;
    VCPLXMUL(cr3, ci3, LD_PS1(wa3[i - 2]), LD_PS1(wa3[i - 1]));
    d[3 * ds]     = cr3;
    d[3 * ds + 1] = ci3;
  }

  // radb4 for an even ido, block by block. ch0 to ch3 are row k of the legs;
  // all four fill from the front. lines, c0 to c3 and e0 to e3 as in rowsf.
  static ALWAYS_INLINE(void) rowsb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int flags, const bool lines)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += ido) {
      const Vec* RESTRICT block = cc + 4 * k;
      Vec* RESTRICT       ch0   = ch + k;
      Vec* RESTRICT       ch1   = ch0 + leg_size;
      Vec* RESTRICT       ch2   = ch0 + 2 * leg_size;
      Vec* RESTRICT       ch3   = ch0 + 3 * leg_size;
      Reg                 o[8], q[8], c0, c1, c2, c3, e0, e1, e2, e3;
      firstb(block[0], block[2 * ido - 1], block[2 * ido], block[4 * ido - 1], c0, c1, c2, c3);
      if (lines && per_line == 4) {
        for (int i = 2; i < ido - 2; i += 4) {
          if (flags & PASS_PREFETCH)
            prefetch<L, +1>(ch0 + i - 2, ch1 + i - 2, ch2 + i - 2, ch3 + i - 2);
          bflyb(block, ido, i, wa1, wa2, wa3, o, 2);
          bflyb(block, ido, i + 2, wa1, wa2, wa3, q, 2);
          store_line(ch0 + i - 2, c0, o[0], o[1], q[0]);
          c0 = q[1];
          store_line(ch1 + i - 2, c1, o[2], o[3], q[2]);
          c1 = q[3];
          store_line(ch2 + i - 2, c2, o[4], o[5], q[4]);
          c2 = q[5];
          store_line(ch3 + i - 2, c3, o[6], o[7], q[6]);
          c3 = q[7];
        }
        bflyb(block, ido, ido - 2, wa1, wa2, wa3, o, 2);
      } else if (lines) {
        for (int i = 2; i < ido; i += 2) {
          if (flags & PASS_PREFETCH)
            prefetch<L, +1>(ch0 + i - 2, ch1 + i - 2, ch2 + i - 2, ch3 + i - 2);
          bflyb(block, ido, i, wa1, wa2, wa3, o, 2);
          store_line(ch0 + i - 2, c0, o[0]);
          c0 = o[1];
          store_line(ch1 + i - 2, c1, o[2]);
          c1 = o[3];
          store_line(ch2 + i - 2, c2, o[4]);
          c2 = o[5];
          store_line(ch3 + i - 2, c3, o[6]);
          c3 = o[7];
        }
      } else {
        ch0[0] = c0;
        ch1[0] = c1;
        ch2[0] = c2;
        ch3[0] = c3;
        for (int i = 2; i < ido; i += 2) {
          if (flags & PASS_PREFETCH)
            prefetch<L, +1>(ch0 + i - 1, ch1 + i - 1, ch2 + i - 1, ch3 + i - 1);
          bflyb(block, ido, i, wa1, wa2, wa3, o, 2);
          Vec *y0 = ch0 + i - 1, *y1 = ch1 + i - 1, *y2 = ch2 + i - 1, *y3 = ch3 + i - 1;
          y0[0] = o[0];
          y0[1] = o[1];
          y1[0] = o[2];
          y1[1] = o[3];
          y2[0] = o[4];
          y2[1] = o[5];
          y3[0] = o[6];
          y3[1] = o[7];
        }
      }
      lastb(block[ido - 1], block[ido], block[3 * ido - 1], block[3 * ido], e0, e1, e2, e3);
      if (lines && per_line == 4) {
        store_line(ch0 + ido - 4, c0, o[0], o[1], e0);
        store_line(ch1 + ido - 4, c1, o[2], o[3], e1);
        store_line(ch2 + ido - 4, c2, o[4], o[5], e2);
        store_line(ch3 + ido - 4, c3, o[6], o[7], e3);
      } else if (lines) {
        store_line(ch0 + ido - 2, c0, e0);
        store_line(ch1 + ido - 2, c1, e1);
        store_line(ch2 + ido - 2, c2, e2);
        store_line(ch3 + ido - 2, c3, e3);
      } else {
        ch0[ido - 1] = e0;
        ch1[ido - 1] = e1;
        ch2[ido - 1] = e2;
        ch3[ido - 1] = e3;
      }
    }
  }

  // bodyb for an even ido > 2 and an even l1: the blocks k and k+1 at a time,
  // the pairs of both in each register (see L::has_wide), the first and the last
  // elements four-lane. For block k+1, the inputs lie 4*ido vectors and the
  // outputs ido vectors after those for block k.
  static ALWAYS_INLINE(void) rows2b(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                    const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                    const Scalar* RESTRICT wa3, const int flags)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += 2 * ido) {
      const Vec* block = cc + 4 * k;
      Vec*       leg0  = ch + k;
      // the pairs of the rows 0 and 2 and the mirrored pairs of the rows 1 and 3
      const Vec *x0 = block + 1, *x2 = block + 2 * ido + 1;
      const Vec *x3 = block + 4 * ido - 3, *x1 = block + 2 * ido - 3;
      // the pairs of the legs
      Vec *y0 = leg0 + 1, *y1 = y0 + leg_size, *y2 = y0 + 2 * leg_size, *y3 = y0 + 3 * leg_size;
      firstb(block, ido, leg0, leg_size);
      firstb(block + 4 * ido, ido, leg0 + ido, leg_size);
      for (int i  = 2; i < ido;
           i += 2, x0 += 2, x2 += 2, x3 -= 2, x1 -= 2, y0 += 2, y1 += 2, y2 += 2, y3 += 2)
      {
        if (flags & PASS_PREFETCH)
          prefetch<L, +1>(y0, y0 + ido, y1, y1 + ido, y2, y2 + ido, y3, y3 + ido);
        const WideVec x0r = Wide::load2(x0, x0 + 4 * ido),
                      x0i = Wide::load2(x0 + 1, x0 + 4 * ido + 1);
        const WideVec x2r = Wide::load2(x2, x2 + 4 * ido),
                      x2i = Wide::load2(x2 + 1, x2 + 4 * ido + 1);
        const WideVec x3r = Wide::load2(x3, x3 + 4 * ido),
                      x3i = Wide::load2(x3 + 1, x3 + 4 * ido + 1);
        const WideVec x1r = Wide::load2(x1, x1 + 4 * ido),
                      x1i = Wide::load2(x1 + 1, x1 + 4 * ido + 1);
        // bflyb
        const WideVec tr1 = Wide::sub(x0r, x3r);
        const WideVec tr2 = Wide::add(x0r, x3r);
        const WideVec ti4 = Wide::sub(x2r, x1r);
        const WideVec tr3 = Wide::add(x2r, x1r);
        Wide::store2(y0, y0 + ido, Wide::add(tr2, tr3));
        WideVec       cr2 = Wide::sub(tr2, tr3);
        const WideVec ti3 = Wide::sub(x2i, x1i);
        const WideVec tr4 = Wide::add(x2i, x1i);
        WideVec       cr1 = Wide::sub(tr1, tr4);
        WideVec       cr3 = Wide::add(tr1, tr4);
        const WideVec ti1 = Wide::add(x0i, x3i);
        const WideVec ti2 = Wide::sub(x0i, x3i);
        Wide::store2(y0 + 1, y0 + ido + 1, Wide::add(ti2, ti3));
        WideVec ci2 = Wide::sub(ti2, ti3);
        WideVec ci1 = Wide::add(ti1, ti4);
        WideVec ci3 = Wide::sub(ti1, ti4);
        wide_cplxmul<L, PFFFT_BACKWARD>(cr1, ci1, wa1 + i - 2);
        Wide::store2(y1, y1 + ido, cr1);
        Wide::store2(y1 + 1, y1 + ido + 1, ci1);
        wide_cplxmul<L, PFFFT_BACKWARD>(cr2, ci2, wa2 + i - 2);
        Wide::store2(y2, y2 + ido, cr2);
        Wide::store2(y2 + 1, y2 + ido + 1, ci2);
        wide_cplxmul<L, PFFFT_BACKWARD>(cr3, ci3, wa3 + i - 2);
        Wide::store2(y3, y3 + ido, cr3);
        Wide::store2(y3 + 1, y3 + ido + 1, ci3);
        keep_pointers(x0, x2, x3, x1, y0, y1, y2, y3);
      }
      lastb(block, ido, leg0, leg_size);
      lastb(block + 4 * ido, ido, leg0 + ido, leg_size);
    }
  }

  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int flags)
  {
    const int leg_size = l1 * ido;
    if constexpr (wide_rows) {
      if (flags & PASS_TWO_ROWS) {
        assume(ido % 2 == 0 && ido > 2 && l1 % 2 == 0);
        rows2b(ido, l1, cc, ch, wa1, wa2, wa3, flags);
        return;
      }
    }
    if (ido % 2 == 0 && (flags & PASS_WHOLE_LINES)) {
      if (ido % per_line == 0) rowsb(ido, l1, cc, ch, wa1, wa2, wa3, flags, true);
      else rowsb(ido, l1, cc, ch, wa1, wa2, wa3, flags, false);
      return;
    }
    if (ido % 2 == 0 && size_t(ido) * sizeof(Vec) <= row_max_bytes &&
        (block_loop_min_bytes == 0 || size_t(4) * l1 * ido * sizeof(Vec) >= block_loop_min_bytes))
    {
      rowsb(ido, l1, cc, ch, wa1, wa2, wa3, flags, false);
      return;
    }
    // This loop has a counter and does not advance pointers. With pointers, GCC would make no
    // separate loop for ido == 1, and Clang would unroll the loop for x86. Both make short
    // transforms slower.
    for (ptrdiff_t k = 0; k < l1; ++k) firstb(cc + 4 * ido * k, ido, ch + ido * k, leg_size);
    if (ido < 2) return;
    if (ido == 3) {
      // one pair per row: i = 2, ic = 1
      for (int k = 0; k < leg_size; k += 3) {
        bflyb(cc + 4 * k, 3, 2, wa1, wa2, wa3, ch + k + 1, leg_size);
      }
      return;
    }
    if (block_loop_min_bytes > 0 && ido == 4) {
      // One pair per row here too. The nested loops below are slower, because they compute the
      // addresses for the loop over i again for each row. Without block_loop_min_bytes, rowsb
      // takes every pass with ido == 4.
      for (int k = 0; k < leg_size; k += 4) {
        bflyb(cc + 4 * k, 4, 2, wa1, wa2, wa3, ch + k + 1, leg_size);
      }
    } else if (ido != 2) {
      for (int k = 0; k < leg_size; k += ido) {
        Vec* RESTRICT y0 = ch + k + 1;  // the pair of leg 0
        for (int i = 2; i < ido; i += 2, y0 += 2) {
          if (flags & PASS_PREFETCH) prefetch_rows<L, 4>(y0, leg_size);
          bflyb(cc + 4 * k, ido, i, wa1, wa2, wa3, y0, leg_size);
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < leg_size; k += ido) lastb(cc + 4 * k, ido, ch + k, leg_size);
  }

  template <int F>
  static NEVER_INLINE(void) radf4(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                  const Scalar* RESTRICT wa3)
  {
    bodyf(ido, l1, cc, ch, wa1, wa2, wa3, F);
  }

  template <int F>
  static NEVER_INLINE(void) radb4(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                  const Scalar* RESTRICT wa3)
  {
    bodyb(ido, l1, cc, ch, wa1, wa2, wa3, F);
  }

  // the kernel for the flags of the pass (with_kernel_flags)
  template <Direction D>
  static ALWAYS_INLINE(void) call(int flags, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa)
  {
    with_kernel_flags(flags, ido, l1, [&](auto F) ALWAYS_INLINE_LAMBDA {
      if constexpr (D == PFFFT_FORWARD) radf4<F>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido);
      else radb4<F>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido);
    });
  }

private:
  // Calls call(FlagSet<F>{}), as with_flags(). F has PASS_TWO_ROWS if the flags have PASS_TWO_ROWS
  // without PASS_WHOLE_LINES and the pass has two blocks to pair (ido even and > 2, l1 even). Else
  // F has PASS_WHOLE_LINES if the flags have it.
  template <class Call>
  static ALWAYS_INLINE(void) with_kernel_flags(int flags, int ido, int l1, const Call& call)
  {
    if (wide_rows && (flags & (PASS_TWO_ROWS | PASS_WHOLE_LINES)) == PASS_TWO_ROWS &&
        ido % 2 == 0 && ido > 2 && l1 % 2 == 0)
    {
      with_flags<L, PASS_TWO_ROWS, PASS_PREFETCH>(flags, call);
    } else {
      with_flags<L, 0, PASS_WHOLE_LINES | PASS_PREFETCH>(flags, call);
    }
  }
};
}  // namespace

#endif  // PFFFT_FFT_PASSES_RADIX_REAL_4_HPP
