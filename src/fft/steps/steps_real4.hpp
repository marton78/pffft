// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The steps between the passes of a real transform and its output, for four lanes: real_finalize
// after the passes of the forward transform, real_preprocess before those of the backward one. The
// ordered transforms have versions of the two that are fused with zreorder. zreorder is here too.
//
// Contract: The input and the output of the ordered versions and of zreorder are different arrays.
// The other two work in place too. A fused function computes what its steps compute one after the
// other.

#ifndef PFFFT_FFT_STEPS_STEPS_REAL4_HPP
#define PFFFT_FFT_STEPS_STEPS_REAL4_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "../math_constants.hpp"
#include "pair_access.hpp"
#include "steps_real.hpp"

#include <cassert>
#include <cstddef>

namespace {

// The steps with four lanes. The fused functions save a sweep over the data: they reorder each
// block right after its finalize step, or right before its preprocess step.
template <class Backend> struct RealSteps<Layout<Backend, 4>>
{
  using L      = Layout<Backend, 4>;
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;
  using Union  = Union_t<L>;

  static constexpr int lanes          = L::lanes;
  static constexpr int block_vecs     = L::block_vecs;
  static constexpr int block_twiddles = L::block_twiddles;

  // A 4x4 block of the real finalize. Its input is r0, i0 and the six vectors at rest, which follow
  // them in the array: block 0 has no r0 and i0 there.
  static ALWAYS_INLINE(void) real_finalize_4x4(Reg r0, Reg i0, const Vec* rest, const Vec* e,
                                               Vec* out)
  {
    Reg r1 = rest[0], i1 = rest[1], r2 = rest[2], i2 = rest[3], r3 = rest[4], i3 = rest[5];
    VTRANSPOSE4(r0, r1, r2, r3);
    VTRANSPOSE4(i0, i1, i2, i3);

    // transformation for each column is:
    //
    // [1   1   1   1   0   0   0   0]   [r0]
    // [1   0  -1   0   0  -1   0   1]   [r1]
    // [1   0  -1   0   0   1   0  -1]   [r2]
    // [1  -1   1  -1   0   0   0   0]   [r3]
    // [0   0   0   0   1   1   1   1] * [i0]
    // [0  -1   0   1  -1   0   1   0]   [i1]
    // [0  -1   0   1   1   0  -1   0]   [i2]
    // [0   0   0   0  -1   1  -1   1]   [i3]

    VCPLXMUL(r1, i1, e[0], e[1]);
    VCPLXMUL(r2, i2, e[2], e[3]);
    VCPLXMUL(r3, i3, e[4], e[5]);

    Reg sr0 = VADD(r0, r2), dr0 = VSUB(r0, r2);
    Reg sr1 = VADD(r1, r3), dr1 = VSUB(r3, r1);
    Reg si0 = VADD(i0, i2), di0 = VSUB(i0, i2);
    Reg si1 = VADD(i1, i3), di1 = VSUB(i3, i1);

    r0 = VADD(sr0, sr1);
    r3 = VSUB(sr0, sr1);
    i0 = VADD(si0, si1);
    i3 = VSUB(si1, si0);
    r1 = VADD(dr0, di1);
    r2 = VSUB(dr0, di1);
    i1 = VSUB(dr1, di0);
    i2 = VADD(dr1, di0);

    out[0] = r0;
    out[1] = i0;
    out[2] = r1;
    out[3] = i1;
    out[4] = r2;
    out[5] = i2;
    out[6] = r3;
    out[7] = i3;
  }

  // Block k >= 1 of the real finalize, to the eight vectors at out. The passes leave the
  // coefficients in the order f0r f1r f1i f2r f2i ... f(n-1)r f(n-1)i f(n)r, so the block starts
  // one vector before in + block_vecs * k. k is a size_t: with an int, GCC makes the loop of
  // real_finalize_reorder_lines longer.
  static ALWAYS_INLINE(void) real_finalize_block(size_t k, const Vec* in, const Vec* e, Vec* out)
  {
    const Vec* block = in + (block_vecs * k - 1);
    real_finalize_4x4(block[0], block[1], block + 2, e + block_twiddles * k, out);
  }

  // Block 0 of the real finalize, to the eight vectors at out. Lane 0 of the block comes from cr
  // and ci, the first and the last input vector, with s = 1/sqrt(2):
  //
  //                     [cr0 cr1 cr2 cr3 ci0 ci1 ci2 ci3]
  //
  //  [xr0 = X(0)      ] [1   1   1   1   0   0   0   0]
  //  [xr1 = Re X(N/8) ] [0   0   0   0   1   s   0  -s]
  //  [xr2 = Re X(N/4) ] [1   0  -1   0   0   0   0   0]
  //  [xr3 = Re X(3N/8)] [0   0   0   0   1  -s   0   s]
  //  [xi0 = X(N/2)    ] [1  -1   1  -1   0   0   0   0]
  //  [xi1 = Im X(N/8) ] [0   0   0   0   0  -s  -1  -s]
  //  [xi2 = Im X(N/4) ] [0  -1   0   1   0   0   0   0]
  //  [xi3 = Im X(3N/8)] [0   0   0   0   0  -s   1  -s]
  //
  // X(k) is coefficient k of the real transform of length N. X(0) and the
  // Nyquist coefficient X(N/2) are real, so they share one complex element: xi0
  // holds X(N/2), not an imaginary part.
  //
  // The scalars go into the vectors in registers (VSET_LANE0). With a store of
  // each scalar into the vector in memory, a load of the vector would follow,
  // which store forwarding cannot serve, so the CPU would wait each time.
  static ALWAYS_INLINE(void) real_finalize_first_block(int Ncvec, const Vec* in, const Vec* e,
                                                       Vec* out)
  {
    static const Scalar s = Scalar(M_SQRT1_2);
    Union               cr, ci;
    cr.v = in[0];
    ci.v = in[Ncvec * 2 - 1];
    Reg o[8];
    real_finalize_4x4(VZERO(), VZERO(), in + 1, e, o);

    const Scalar xr0 = (cr.f[0] + cr.f[2]) + (cr.f[1] + cr.f[3]);
    const Scalar xi0 = (cr.f[0] + cr.f[2]) - (cr.f[1] + cr.f[3]);
    const Scalar xr2 = (cr.f[0] - cr.f[2]);
    const Scalar xi2 = (cr.f[3] - cr.f[1]);
    const Scalar xr1 = ci.f[0] + s * (ci.f[1] - ci.f[3]);
    const Scalar xi1 = -ci.f[2] - s * (ci.f[1] + ci.f[3]);
    const Scalar xr3 = ci.f[0] - s * (ci.f[1] - ci.f[3]);
    const Scalar xi3 = ci.f[2] - s * (ci.f[1] + ci.f[3]);

    out[0] = VSET_LANE0(o[0], xr0);
    out[1] = VSET_LANE0(o[1], xi0);
    out[2] = VSET_LANE0(o[2], xr1);
    out[3] = VSET_LANE0(o[3], xi1);
    out[4] = VSET_LANE0(o[4], xr2);
    out[5] = VSET_LANE0(o[5], xi2);
    out[6] = VSET_LANE0(o[6], xr3);
    out[7] = VSET_LANE0(o[7], xi3);
  }

  // In place too: then a block writes over the first input of the next one, and the loop holds this
  // input in a register.
  static ALWAYS_INLINE(void) real_finalize_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const int blocks = Ncvec / lanes;
    if (in == out) {
      Reg r0 = in[block_vecs - 1];
      real_finalize_first_block(Ncvec, in, e, out);
      for (int k = 1; k < blocks; ++k) {
        Vec*      block = out + block_vecs * k;
        const Reg next  = block[block_vecs - 1];
        real_finalize_4x4(r0, block[0], block + 1, e + block_twiddles * k, block);
        r0 = next;
      }
      return;
    }
    real_finalize_first_block(Ncvec, in, e, out);
    for (int k = 1; k < blocks; ++k) real_finalize_block(k, in, e, out + block_vecs * k);
  }

  static NEVER_INLINE(void) real_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    real_finalize_body(Ncvec, in, out, e);
  }

  // The two forward and the two backward streams of real_finalize_reorder without
  // L::store_by_pairs, from o[0..7], block 0, which the caller has computed. A backward stream is
  // filled from its end. It is shifted by one pair, as zreorder's reversed_copy leaves it: a vector
  // takes a pair of the block before, and the first pair of block 0 goes to the other end. So a
  // loop carries for each backward stream the next vector to write (carry_c, carry_d) and the last
  // pairs (last_c, last_d), and at the end needs the first pairs of block 0 (first_c, first_d).

  // one block per step
  static ALWAYS_INLINE(void) real_finalize_reorder_blocks(int blocks, const Vec* in, Vec* out,
                                                          const Vec* e, Vec* o)
  {
    Vec *a = out, *b = out + 4 * blocks;               // forward streams
    Vec *c = out + 4 * blocks, *d = out + 8 * blocks;  // backward streams, from the end
    Reg  first_c, last_c, first_d, last_d;
    INTERLEAVE2(o[0], o[1], a[0], a[1]);
    INTERLEAVE2(o[4], o[5], b[0], b[1]);
    INTERLEAVE2(o[2], o[3], first_c, last_c);
    INTERLEAVE2(o[6], o[7], first_d, last_d);
    Reg carry_c = VSWAPHL(first_c, last_c), carry_d = VSWAPHL(first_d, last_d);
    a += 2;
    b += 2;
    for (int k = 1; k < blocks; ++k) {
      Reg a0, a1, b0, b1, c0, c1, d0, d1;
      real_finalize_block(k, in, e, o);
      INTERLEAVE2(o[0], o[1], a0, a1);
      INTERLEAVE2(o[4], o[5], b0, b1);
      INTERLEAVE2(o[2], o[3], c0, c1);
      INTERLEAVE2(o[6], o[7], d0, d1);
      a[0]     = a0;
      a[1]     = a1;
      a       += 2;
      b[0]     = b0;
      b[1]     = b1;
      b       += 2;
      c       -= 2;
      c[0]     = VSWAPHL(last_c, c0);
      c[1]     = carry_c;
      d       -= 2;
      d[0]     = VSWAPHL(last_d, d0);
      d[1]     = carry_d;
      carry_c  = VSWAPHL(c0, c1);
      last_c   = c1;
      carry_d  = VSWAPHL(d0, d1);
      last_d   = d1;
    }
    c[-2] = VSWAPHL(last_c, first_c);
    c[-1] = carry_c;
    d[-2] = VSWAPHL(last_d, first_d);
    d[-1] = carry_d;
  }

  // Two blocks per step, for PASS_WHOLE_LINES with 16-byte vectors and an even number of blocks:
  // each stream gets a whole 64-byte line at a time. The backward streams lie a vector off the
  // lines, so a step writes the carried vector, those of its own block and the first of the next
  // block.
  static ALWAYS_INLINE(void) real_finalize_reorder_lines(int blocks, const Vec* in, Vec* out,
                                                         const Vec* e, Vec* o)
  {
    Vec *a = out, *b = out + 4 * blocks;               // forward streams
    Vec *c = out + 4 * blocks, *d = out + 8 * blocks;  // backward streams, from the end
    Reg  a0, a1, b0, b1, first_c, last_c, first_d, last_d;
    INTERLEAVE2(o[0], o[1], a0, a1);
    INTERLEAVE2(o[4], o[5], b0, b1);
    INTERLEAVE2(o[2], o[3], first_c, last_c);
    INTERLEAVE2(o[6], o[7], first_d, last_d);
    Reg carry_c = VSWAPHL(first_c, last_c), carry_d = VSWAPHL(first_d, last_d);
    // the steps take blocks k and k + 1 (k odd), the last one the last block
    for (int k = 1; k < blocks; k += 2) {
      Reg q[8];
      Reg a2, a3, b2, b3, c0, c1, d0, d1;  // of block k
      Reg c2, c3, d2, d3;                  // of block k + 1
      real_finalize_block(k, in, e, o);
      INTERLEAVE2(o[0], o[1], a2, a3);
      INTERLEAVE2(o[4], o[5], b2, b3);
      INTERLEAVE2(o[2], o[3], c0, c1);
      INTERLEAVE2(o[6], o[7], d0, d1);
      if (k + 1 < blocks) {
        real_finalize_block(k + 1, in, e, q);
        INTERLEAVE2(q[2], q[3], c2, c3);
        INTERLEAVE2(q[6], q[7], d2, d3);
      } else {
        c2 = first_c;
        d2 = first_d;
        c3 = d3 = VZERO();  // unused
      }
      a[0]  = a0;
      a[1]  = a1;
      a[2]  = a2;
      a[3]  = a3;
      a    += 4;
      b[0]  = b0;
      b[1]  = b1;
      b[2]  = b2;
      b[3]  = b3;
      b    += 4;
      c    -= 4;
      c[0]  = VSWAPHL(c1, c2);
      c[1]  = VSWAPHL(c0, c1);
      c[2]  = VSWAPHL(last_c, c0);
      c[3]  = carry_c;
      d    -= 4;
      d[0]  = VSWAPHL(d1, d2);
      d[1]  = VSWAPHL(d0, d1);
      d[2]  = VSWAPHL(last_d, d0);
      d[3]  = carry_d;
      if (k + 1 < blocks) {
        INTERLEAVE2(q[0], q[1], a0, a1);
        INTERLEAVE2(q[4], q[5], b0, b1);
        carry_c = VSWAPHL(c2, c3);
        last_c  = c3;
        carry_d = VSWAPHL(d2, d3);
        last_d  = d3;
      }
    }
  }

  // real_finalize, then zreorder forward. The finalize writes a
  // block of 8 vectors o[0..7] per k; the reorder sends o[0..1] and o[4..5]
  // forward from out and out + N/2, o[2..3] and o[6..7] backward from out + N/2
  // and out + N, as reversed_copy does. lines (PASS_WHOLE_LINES): each stream gets a
  // whole 64-byte line at a time.
  static ALWAYS_INLINE(void) real_finalize_reorder_body(int Ncvec, const Vec* in, Vec* out,
                                                        const Vec* e, [[maybe_unused]] bool lines)
  {
    const int blocks = Ncvec / lanes;
    assert(in != out);
    Reg o[8];
    real_finalize_first_block(Ncvec, in, e, o);

    if constexpr (L::store_by_pairs) {  // each stream gets a whole line per block
      // the streams of o[0..1], o[2..3], o[4..5], o[6..7]; m scalars each
      Scalar *A = as_scalars(out), *C = as_scalars(out + 2 * blocks),
             *B = as_scalars(out + 4 * blocks), *D = as_scalars(out + 6 * blocks);
      const int m = 8 * blocks;
      INTERLEAVE2_TO(o[0], o[1], A);
      INTERLEAVE2_TO(o[4], o[5], B);
      PairMoves<L>::store(o[2], o[3], C, C + m - 2, C + m - 4, C + m - 6);
      PairMoves<L>::store(o[6], o[7], D, D + m - 2, D + m - 4, D + m - 6);
      for (int k = 1; k < blocks; ++k) {
        Scalar *c = C + m - 8 * k, *d = D + m - 8 * k;
        real_finalize_block(k, in, e, o);
        INTERLEAVE2_TO(o[0], o[1], A + 8 * k);
        INTERLEAVE2_TO(o[4], o[5], B + 8 * k);
        PairMoves<L>::store(o[2], o[3], c, c - 2, c - 4, c - 6);
        PairMoves<L>::store(o[6], o[7], d, d - 2, d - 4, d - 6);
      }
    } else {
      if (lines && sizeof(Vec) == 16 && blocks % 2 == 0)
        real_finalize_reorder_lines(blocks, in, out, e, o);
      else real_finalize_reorder_blocks(blocks, in, out, e, o);
    }
  }

  static NEVER_INLINE(void) real_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                                  bool lines)
  {
    real_finalize_reorder_body(Ncvec, in, out, e, lines);
  }

  // A 4x4 block of the real preprocess. first: block 0 has no r0 and i0, so only the six vectors
  // after them go to out.
  static ALWAYS_INLINE(void) real_preprocess_4x4(const Vec* in, const Vec* e, Vec* out, bool first)
  {
    // transformation for each column is:
    //
    // [1   1   1   1   0   0   0   0]   [r0]
    // [1   0   0  -1   0  -1  -1   0]   [r1]
    // [1  -1  -1   1   0   0   0   0]   [r2]
    // [1   0   0  -1   0   1   1   0]   [r3]
    // [0   0   0   0   1  -1   1  -1] * [i0]
    // [0  -1   1   0   1   0   0   1]   [i1]
    // [0   0   0   0   1   1  -1  -1]   [i2]
    // [0   1  -1   0   1   0   0   1]   [i3]

    Reg sr0 = VADD(in[0], in[6]), dr0 = VSUB(in[0], in[6]);
    Reg sr1 = VADD(in[2], in[4]), dr1 = VSUB(in[2], in[4]);
    Reg si0 = VADD(in[1], in[7]), di0 = VSUB(in[1], in[7]);
    Reg si1 = VADD(in[3], in[5]), di1 = VSUB(in[3], in[5]);

    Reg r0 = VADD(sr0, sr1), r2 = VSUB(sr0, sr1);
    Reg r1 = VSUB(dr0, si1), r3 = VADD(dr0, si1);
    Reg i0 = VSUB(di0, di1), i2 = VADD(di0, di1);
    Reg i1 = VSUB(si0, dr1), i3 = VADD(si0, dr1);

    VCPLXMULCONJ(r1, i1, e[0], e[1]);
    VCPLXMULCONJ(r2, i2, e[2], e[3]);
    VCPLXMULCONJ(r3, i3, e[4], e[5]);

    VTRANSPOSE4(r0, r1, r2, r3);
    VTRANSPOSE4(i0, i1, i2, i3);

    if (!first) {
      *out++ = r0;
      *out++ = i0;
    }
    out[0] = r1;
    out[1] = i1;
    out[2] = r2;
    out[3] = i2;
    out[4] = r3;
    out[5] = i3;
  }

  // The coefficients X(q*N/8), q = 0..4, for real_preprocess_edges: lane 0 of the eight vectors of
  // block 0, before that block is preprocessed. Xr[0] = X(0) and Xi[0] = X(N/2), both real; Xr[q]
  // and Xi[q] are the real and the imaginary part of X(q*N/8) for q = 1..3.
  static ALWAYS_INLINE(void) real_preprocess_lane0(const Vec* block0, Scalar* Xr, Scalar* Xi)
  {
    for (int q = 0; q < 4; ++q) {
      Xr[q] = as_scalars(block0)[8 * q];
      Xi[q] = as_scalars(block0)[8 * q + 4];
    }
  }

  // The first and the last vector of the output of the real preprocess, cr and ci, with s =
  // sqrt(2):
  //
  //        [Xr0 Xr1 Xr2 Xr3 Xi0 Xi1 Xi2 Xi3]
  //
  //  [cr0] [1   0   2   0   1   0   0   0]
  //  [cr1] [1   0   0   0  -1   0  -2   0]
  //  [cr2] [1   0  -2   0   1   0   0   0]
  //  [cr3] [1   0   0   0  -1   0   2   0]
  //  [ci0] [0   2   0   2   0   0   0   0]
  //  [ci1] [0   s   0  -s   0  -s   0  -s]
  //  [ci2] [0   0   0   0   0  -2   0   2]
  //  [ci3] [0  -s   0   s   0  -s   0  -s]
  static ALWAYS_INLINE(void) real_preprocess_edges(const Scalar* Xr, const Scalar* Xi, int Ncvec,
                                                   Vec* out)
  {
    static const Scalar s = Scalar(M_SQRT2);

    Scalar* cr = as_scalars(out);
    cr[0]      = (Xr[0] + Xi[0]) + 2 * Xr[2];
    cr[1]      = (Xr[0] - Xi[0]) - 2 * Xi[2];
    cr[2]      = (Xr[0] + Xi[0]) - 2 * Xr[2];
    cr[3]      = (Xr[0] - Xi[0]) + 2 * Xi[2];
    Scalar* ci = as_scalars(out + (2 * Ncvec - 1));
    ci[0]      = 2 * (Xr[1] + Xr[3]);
    ci[1]      = s * (Xr[1] - Xr[3]) - s * (Xi[1] + Xi[3]);
    ci[2]      = 2 * (Xi[3] - Xi[1]);
    ci[3]      = -s * (Xr[1] - Xr[3]) - s * (Xi[1] + Xi[3]);
  }

  // Block k >= 1 of the real preprocess, from the eight vectors at in. It starts one vector before
  // out + block_vecs * k, as in real_finalize_block.
  static ALWAYS_INLINE(void) real_preprocess_block(size_t k, const Vec* in, const Vec* e, Vec* out)
  {
    real_preprocess_4x4(in, e + block_twiddles * k, out + (block_vecs * k - 1), false);
  }

  // In place too: a block loads its input before it stores. The one vector that it stores outside
  // of its place is the last input of the block before. The edges come last.
  static ALWAYS_INLINE(void) real_preprocess_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const int blocks = Ncvec / lanes;
    Scalar    Xr[4], Xi[4];
    real_preprocess_lane0(in, Xr, Xi);
    real_preprocess_4x4(in, e, out + 1, true);
    for (int k = 1; k < blocks; ++k) real_preprocess_block(k, in + block_vecs * k, e, out);
    real_preprocess_edges(Xr, Xi, Ncvec, out);
  }

  static NEVER_INLINE(void) real_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    real_preprocess_body(Ncvec, in, out, e);
  }

  // one vector pair of unreversed_copy(blocks, in, ...): the pair it writes j-th
  static ALWAYS_INLINE(void) unreversed_pair(int j, int blocks, const Vec* in, Vec* o0, Vec* o1)
  {
    Reg a = in[2 * j], b = in[2 * j + 1], c = in[j == blocks - 1 ? 0 : 2 * j + 2];
    Reg h0 = VSWAPHL(b, c), g1 = VSWAPHL(a, b);
    UNINTERLEAVE2(h0, g1, *o0, *o1);
  }

  // block k of what zreorder backward writes from in. blocks is the number of
  // blocks in the array.
  static ALWAYS_INLINE(void) zreorder_backward_block(int k, int blocks, const Vec* in, Vec* blk)
  {
    if constexpr (L::load_by_pairs) {
      // the streams of blk[0..1], blk[2..3], blk[4..5], blk[6..7]; m scalars each
      const Scalar *A = as_scalars(in), *C = as_scalars(in + 2 * blocks);
      const Scalar *B = as_scalars(in + 4 * blocks), *D = as_scalars(in + 6 * blocks);
      const int     m = 8 * blocks;
      const Scalar *c = C + m - 8 * k, *d = D + m - 8 * k;
      UNINTERLEAVE2_FROM(A + 8 * k, blk[0], blk[1]);
      UNINTERLEAVE2_FROM(B + 8 * k, blk[4], blk[5]);
      PairMoves<L>::load(k ? c : C, c - 2, c - 4, c - 6, &blk[2], &blk[3]);
      PairMoves<L>::load(k ? d : D, d - 2, d - 4, d - 6, &blk[6], &blk[7]);
    } else {
      UNINTERLEAVE2(in[2 * k], in[2 * k + 1], blk[0], blk[1]);
      UNINTERLEAVE2(in[2 * (2 * blocks + k)], in[2 * (2 * blocks + k) + 1], blk[4], blk[5]);
      unreversed_pair(blocks - 1 - k, blocks, in + 2 * blocks, &blk[2], &blk[3]);
      unreversed_pair(blocks - 1 - k, blocks, in + 6 * blocks, &blk[6], &blk[7]);
    }
  }

  // zreorder backward, then real_preprocess
  static ALWAYS_INLINE(void) real_reorder_preprocess_body(int Ncvec, const Vec* in, Vec* out,
                                                          const Vec* e)
  {
    const int blocks = Ncvec / lanes;
    assert(in != out);
    Reg blk[8];
    zreorder_backward_block(0, blocks, in, blk);
    Scalar Xr[4], Xi[4];
    real_preprocess_lane0(blk, Xr, Xi);
    real_preprocess_4x4(blk, e, out + 1, true);
    for (int k = 1; k < blocks; ++k) {
      zreorder_backward_block(k, blocks, in, blk);
      real_preprocess_block(k, blk, e, out);
    }
    real_preprocess_edges(Xr, Xi, Ncvec, out);
  }

  static NEVER_INLINE(void) real_reorder_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                    const Vec* e)
  {
    real_reorder_preprocess_body(Ncvec, in, out, e);
  }

  // Eight complex numbers in the order 0 1 2 3 4 5 6 7 become 0 7 6 5 4 3 2 1, any other count n of
  // them 0 n-1 ... 2 1. The input is N groups of four, in_stride vectors apart, each a vector of
  // real parts and one of imaginary parts. The output is pairs [re im], two per vector, and is
  // written from its end out down.
  static void reversed_copy(ptrdiff_t N, const Vec* in, int in_stride, Vec* out)
  {
    Reg first, before;  // the pairs 0 1 of the input; the last two pairs of the group before
    INTERLEAVE2(in[0], in[1], first, before);
    *--out = VSWAPHL(first, before);  // VSWAPHL([a b], [c d]) is [c b]
    for (ptrdiff_t k = 1; k < N; ++k) {
      Reg lo, hi;
      in += in_stride;
      INTERLEAVE2(in[0], in[1], lo, hi);
      *--out = VSWAPHL(before, lo);
      *--out = VSWAPHL(lo, hi);
      before = hi;
    }
    *--out = VSWAPHL(before, first);
  }

  // The inverse of reversed_copy: N groups of four complex numbers, read from in up and written
  // out_stride vectors apart. The first group written is the last one in the order of the numbers,
  // so out is its address and out_stride is negative.
  static void unreversed_copy(ptrdiff_t N, const Vec* in, Vec* out, int out_stride)
  {
    Reg first = *in++, before = first;  // before: the vector before the two of this group
    for (ptrdiff_t k = 1; k < N; ++k) {
      Reg lo = *in++, hi = *in++;
      before = VSWAPHL(before, lo);
      lo     = VSWAPHL(lo, hi);
      UNINTERLEAVE2(lo, before, out[0], out[1]);
      out    += out_stride;
      before  = hi;
    }
    Reg lo = *in;
    before = VSWAPHL(before, lo);
    lo     = VSWAPHL(lo, first);
    UNINTERLEAVE2(lo, before, out[0], out[1]);
  }

  // From the internal order of the output to the canonical one, and back. The last argument is for
  // eight lanes only.
  static ALWAYS_INLINE(void) zreorder(ptrdiff_t blocks, const Vec* in, Vec* out,
                                      Direction direction, bool /* lines */)
  {
    // The canonical order has four streams of a quarter each. Two vectors of every block of eight
    // belong to each. Streams 0 and 2 go up with k, streams 1 and 3 go down.
    const ptrdiff_t quarter = 2 * blocks;
    if (direction == PFFFT_FORWARD) {
      Vec *stream0 = out, *stream2 = out + 2 * quarter;
      for (ptrdiff_t k = 0; k < blocks; ++k) {
        const Vec* block = in + L::block_vecs * k;
        INTERLEAVE2(block[0], block[1], stream0[2 * k], stream0[2 * k + 1]);
        INTERLEAVE2(block[4], block[5], stream2[2 * k], stream2[2 * k + 1]);
      }
      Vec *end1 = out + 2 * quarter, *end3 = out + 4 * quarter;
      reversed_copy(blocks, in + 2, L::block_vecs, end1);
      reversed_copy(blocks, in + 6, L::block_vecs, end3);
    } else {
      const Vec *stream0 = in, *stream1 = in + quarter;
      const Vec *stream2 = in + 2 * quarter, *stream3 = in + 3 * quarter;
      for (ptrdiff_t k = 0; k < blocks; ++k) {
        Vec* block = out + L::block_vecs * k;
        UNINTERLEAVE2(stream0[2 * k], stream0[2 * k + 1], block[0], block[1]);
        UNINTERLEAVE2(stream2[2 * k], stream2[2 * k + 1], block[4], block[5]);
      }
      Vec* last_block = out + L::block_vecs * (blocks - 1);
      unreversed_copy(blocks, stream1, last_block + 2, -L::block_vecs);
      unreversed_copy(blocks, stream3, last_block + 6, -L::block_vecs);
    }
  }
};

}  // namespace

#endif  // PFFFT_FFT_STEPS_STEPS_REAL4_HPP
