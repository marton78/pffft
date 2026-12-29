// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The steps between the passes of a real transform and its output, for eight lanes: finalize after
// the passes of the forward transform, preprocess before those of the backward one, both with and
// without the reordering, and zreorder.
//
// Contract: The input and the output of the ordered versions and of zreorder are different arrays.
// finalize and preprocess work in place too. Only a layout with eight lanes whose has_real is true
// uses these steps.
//
// The backend must have load_block8, store_block8, load_pairs, store_pairs and shift_in
// (simd/pf_rvv_f32.h).

#ifndef PFFFT_FFT_STEPS_STEPS_REAL8_HPP
#define PFFFT_FFT_STEPS_STEPS_REAL8_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "../math_constants.hpp"
#include "cplx_block.hpp"
#include "cplx_block8.hpp"
#include "steps_real.hpp"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace {

// The steps with eight lanes.
//
// A transform of length N is 8 real transforms of length n = N/8. Lane q runs the one of the
// values x[q + 8m]. The passes leave the first half of its spectrum F_q in the order of FFTPACK:
// f0r f1r f1i f2r f2i ... f(n/2)r. The spectrum X of the whole transform is
//
//   X[k + s*n] = sum over q of w8^(q*s) * (w^(q*k) * F_q[k]),  w = exp(-2 pi i/N), w8 = w^n
//
// with s = 0..7 and k = 0..n/2-1. This is the step of a complex transform of length N/2 (twiddles,
// then a DFT of length 8), so CplxBlock does it. A block has k = 8b .. 8b+7. Its pair of vectors s
// has X[k + s*n], also for s >= 4, the upper half of the spectrum. In the canonical order, these
// are the conjugates X[(8-s)*n - k].
//
// Only k = 0 is different: F_q[0] and F_q[n/2] are real and share a place, lane 0 of block 0. The
// struct Edges has the 8 pairs of this lane.
template <class Backend> struct RealSteps<Layout<Backend, 8>>
{
  using L      = Layout<Backend, 8>;
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;
  using Block  = CplxBlock<L>;

  static constexpr int lanes          = L::lanes;
  static constexpr int block_vecs     = L::block_vecs;
  static constexpr int block_twiddles = L::block_twiddles;

  // Lane 0 of block 0: the pair s is
  // - X[0] and X[N/2], both real, for s = 0;
  // - X[s*n] for s = 1..3;
  // - X[s*n + n/2] for s = 4..7. The canonical order has the conjugate X[(8-s)*n - n/2].
  struct Edges
  {
    Scalar re[8], im[8];

    static constexpr Scalar h = Scalar(M_SQRT1_2);
    static constexpr Scalar c = Scalar(0.92387953251128675613);  // cos(pi/8)
    static constexpr Scalar s = Scalar(0.38268343236508977173);  // sin(pi/8)

    // from the first and the last vector of the passes, F_q[0] and F_q[n/2]
    ALWAYS_INLINE(void) finalize(const Scalar* first, const Scalar* last)
    {
      {
        // the DFT of length 8 of real numbers
        const Scalar* x  = first;
        const Scalar  a0 = x[0] + x[4], a1 = x[0] - x[4], b0 = x[2] + x[6], b1 = x[2] - x[6];
        const Scalar  d0 = x[1] + x[5], d1 = x[1] - x[5], g0 = x[3] + x[7], g1 = x[3] - x[7];
        const Scalar  p = a0 + b0, q = d0 + g0, u = h * (d1 - g1), v = h * (d1 + g1);
        re[0] = p + q;
        im[0] = p - q;
        re[1] = a1 + u;
        im[1] = -b1 - v;
        re[2] = a0 - b0;
        im[2] = g0 - d0;
        re[3] = a1 - u;
        im[3] = b1 - v;
      }
      {
        // The same for the odd multiples of half a step. y is x times the root of unity of its
        // index. Its imaginary part has the other sign here.
        const Scalar* x   = last;
        const Scalar  y2r = h * (x[2] - x[6]), y2i = h * (x[2] + x[6]);
        const Scalar  y1r = c * x[1] - s * x[5], y1i = c * x[5] + s * x[1];
        const Scalar  y3r = s * x[3] - c * x[7], y3i = s * x[7] + c * x[3];
        const Scalar  ar = x[0] + y2r, ai = x[4] + y2i, dr = x[0] - y2r, di = x[4] - y2i;
        const Scalar  br = y1r + y3r, bi = y1i + y3i, gr = y1r - y3r, gi = y1i - y3i;
        re[4] = ar - br;
        im[4] = bi - ai;
        re[5] = dr - gi;
        im[5] = di + gr;
        re[6] = dr + gi;
        im[6] = gr - di;
        re[7] = ar + br;
        im[7] = ai + bi;
      }
    }

    // the inverse of finalize, times 8
    ALWAYS_INLINE(void) preprocess(Scalar* first, Scalar* last) const
    {
      {
        Scalar*      x  = first;
        const Scalar p0 = re[0] + im[0], p1 = re[0] - im[0];
        const Scalar r2 = 2 * re[2], i2 = 2 * im[2];
        const Scalar rs = 2 * (re[1] + re[3]), rd = Scalar(M_SQRT2) * (re[1] - re[3]);
        const Scalar id = 2 * (im[3] - im[1]), is = Scalar(M_SQRT2) * (im[1] + im[3]);
        const Scalar a0 = p0 + r2, a2 = p0 - r2, a1 = p1 - i2, a3 = p1 + i2;
        x[0] = a0 + rs;
        x[4] = a0 - rs;
        x[2] = a2 + id;
        x[6] = a2 - id;
        x[1] = a1 + (rd - is);
        x[5] = a1 - (rd - is);
        x[3] = a3 - (rd + is);
        x[7] = a3 + (rd + is);
      }
      {
        Scalar*      x  = last;
        const Scalar ar = re[7] + re[4], ai = im[7] - im[4], br = re[7] - re[4], bi = im[7] + im[4];
        const Scalar dr = re[5] + re[6], di = im[5] - im[6], gr = im[5] + im[6], gi = re[6] - re[5];
        const Scalar y1r = 2 * (br + gr), y1i = 2 * (bi + gi);
        const Scalar y2r = Scalar(M_SQRT2) * (ar - dr), y2i = Scalar(M_SQRT2) * (ai - di);
        const Scalar y3r = 2 * (br - gr), y3i = 2 * (bi - gi);
        x[0] = 2 * (ar + dr);
        x[4] = 2 * (ai + di);
        x[1] = c * y1r + s * y1i;
        x[5] = c * y1i - s * y1r;
        x[2] = y2i + y2r;
        x[6] = y2i - y2r;
        x[3] = s * y3r + c * y3i;
        x[7] = s * y3i - c * y3r;
      }
    }

    // In the internal order, block 0. These four functions have no loops, but fold expressions: GCC
    // would vectorize a loop, with a scatter store and through the stack.
    ALWAYS_INLINE(void) store(Vec* block0) const
    {
      for_pairs([&](auto S) ALWAYS_INLINE_LAMBDA {
        Scalar* x = as_scalars(block0 + 2 * S);
        x[0]      = re[S];
        x[lanes]  = im[S];
      });
    }

    ALWAYS_INLINE(void) load(const Vec* block0)
    {
      for_pairs([&](auto S) ALWAYS_INLINE_LAMBDA {
        const Scalar* x = as_scalars(block0 + 2 * S);
        re[S]           = x[0];
        im[S]           = x[lanes];
      });
    }

    // In the canonical order. Two pairs next to each other are half = n / 2 pairs apart, and that
    // is 16 * blocks scalars. The pairs s >= 4 are conjugated and in the falling order.
    ALWAYS_INLINE(void) store_ordered(Vec* out, ptrdiff_t blocks) const
    {
      for_pairs([&](auto S) ALWAYS_INLINE_LAMBDA {
        Scalar* x = as_scalars(out) + place<S> * (16 * blocks);
        x[0]      = re[S];
        x[1]      = S < 4 ? im[S] : -im[S];
      });
    }

    ALWAYS_INLINE(void) load_ordered(const Vec* in, ptrdiff_t blocks)
    {
      for_pairs([&](auto S) ALWAYS_INLINE_LAMBDA {
        const Scalar* x = as_scalars(in) + place<S> * (16 * blocks);
        re[S]           = x[0];
        im[S]           = S < 4 ? x[1] : -x[1];
      });
    }

  private:
    // the place of pair S in the canonical order
    template <int S> static constexpr int place = S < 4 ? 2 * S : 15 - 2 * S;

    // calls call(S) for the pairs S = 0..7, each a std::integral_constant
    template <class Call> static ALWAYS_INLINE(void) for_pairs(const Call& call)
    {
      call_with<0, 1, 2, 3, 4, 5, 6, 7>(call);
    }

    template <int... S, class Call> static ALWAYS_INLINE(void) call_with(const Call& call)
    {
      (call(std::integral_constant<int, S>{}), ...);
    }
  };

  // The canonical order has 8 rows of half a transform of a lane. Pair s < 4 of the blocks makes
  // the row 2s, upwards. Pair s >= 4 makes the row 15 - 2s, downwards and conjugated: element j of
  // block k is j + 8k before the end of the row. For j = k = 0 this is the first element of the
  // next row, which has another value. The edges come last and correct it. After the last row there
  // is no element, so block 0 has a function of its own for this row.
  static ALWAYS_INLINE(Scalar*) row_end(Vec* x, int s, ptrdiff_t blocks)
  {
    return as_scalars(x) + 32 * (8 - s) * blocks;
  }

  static ALWAYS_INLINE(const Scalar*) row_end(const Vec* x, int s, ptrdiff_t blocks)
  {
    return as_scalars(x) + 32 * (8 - s) * blocks;
  }

  static ALWAYS_INLINE(void) store_rows_up(const Block& b, Vec* out, ptrdiff_t k, ptrdiff_t blocks)
  {
    Scalar* row = as_scalars(out + 2 * k);  // in row 0. Row 2 is 32 * blocks scalars after it.
    Ops::template store_pairs<0, false>(row, b.r0, b.i0);
    Ops::template store_pairs<1, false>(row + 32 * blocks, b.r1, b.i1);
    Ops::template store_pairs<2, false>(row + 64 * blocks, b.r2, b.i2);
    Ops::template store_pairs<3, false>(row + 96 * blocks, b.r3, b.i3);
  }

  template <bool First>
  static ALWAYS_INLINE(void) store_ordered(const Block& b, Vec* out, ptrdiff_t k, ptrdiff_t blocks)
  {
    store_rows_up(b, out, k, blocks);
    const ptrdiff_t first = -16 * k - 14;
    const Reg       zero  = VZERO();
    if constexpr (First) {
      alignas(2 * sizeof(Scalar)) Scalar last_row[16];
      Scalar*                            end = row_end(out, 4, blocks);
      Ops::template store_pairs<4, true>(last_row, b.r4, VSUB(zero, b.i4));
      for (int j = 0; j < 14; ++j) end[j - 14] = last_row[j];
    } else {
      Ops::template store_pairs<4, true>(row_end(out, 4, blocks) + first, b.r4, VSUB(zero, b.i4));
    }
    Ops::template store_pairs<5, true>(row_end(out, 5, blocks) + first, b.r5, VSUB(zero, b.i5));
    Ops::template store_pairs<6, true>(row_end(out, 6, blocks) + first, b.r6, VSUB(zero, b.i6));
    Ops::template store_pairs<7, true>(row_end(out, 7, blocks) + first, b.r7, VSUB(zero, b.i7));
  }

  // The same with whole cache lines, for arrays larger than the L1 data cache. The blocks run from
  // the last one to the first one. A line of a row downwards has the lanes 1 to 7 of block k and
  // lane 0 of block k + 1, which the carry has. In store_ordered, two blocks write every line, and
  // the line can leave the cache between them. The carry of the last block has the first elements
  // of the rows. The edges correct them.
  struct Carry
  {
    Scalar re[4], im[4];
  };

  template <int S>
  static ALWAYS_INLINE(void) store_line_down(Scalar* line, Vec re, Vec im, Carry& carry)
  {
    const Scalar re0 = re[0], im0 = im[0];
    Ops::template store_pairs<S, true>(line, Ops::shift_in(re, carry.re[S - 4]),
                                       Ops::shift_in(im, carry.im[S - 4]));
    carry.re[S - 4] = re0;
    carry.im[S - 4] = im0;
  }

  static ALWAYS_INLINE(void) store_ordered_lines(const Block& b, Vec* out, ptrdiff_t k,
                                                 ptrdiff_t blocks, Carry& carry)
  {
    store_rows_up(b, out, k, blocks);
    const ptrdiff_t first = -16 * k - 16;
    const Reg       zero  = VZERO();
    store_line_down<4>(row_end(out, 4, blocks) + first, b.r4, VSUB(zero, b.i4), carry);
    store_line_down<5>(row_end(out, 5, blocks) + first, b.r5, VSUB(zero, b.i5), carry);
    store_line_down<6>(row_end(out, 6, blocks) + first, b.r6, VSUB(zero, b.i6), carry);
    store_line_down<7>(row_end(out, 7, blocks) + first, b.r7, VSUB(zero, b.i7), carry);
  }

  template <bool First>
  static ALWAYS_INLINE(void) load_ordered(Block& b, const Vec* in, ptrdiff_t k, ptrdiff_t blocks)
  {
    const Scalar* row = as_scalars(in + 2 * k);
    Ops::template load_pairs<false>(row, b.r0, b.i0);
    Ops::template load_pairs<false>(row + 32 * blocks, b.r1, b.i1);
    Ops::template load_pairs<false>(row + 64 * blocks, b.r2, b.i2);
    Ops::template load_pairs<false>(row + 96 * blocks, b.r3, b.i3);
    const ptrdiff_t first = -16 * k - 14;
    const Reg       zero  = VZERO();
    if constexpr (First) {
      alignas(2 * sizeof(Scalar)) Scalar last_row[16];
      const Scalar*                      end = row_end(in, 4, blocks);
      for (int j = 0; j < 14; ++j) last_row[j] = end[j - 14];
      last_row[14] = last_row[15] = 0;  // lane 0, which the edges replace
      Ops::template load_pairs<true>(last_row, b.r4, b.i4);
    } else {
      Ops::template load_pairs<true>(row_end(in, 4, blocks) + first, b.r4, b.i4);
    }
    Ops::template load_pairs<true>(row_end(in, 5, blocks) + first, b.r5, b.i5);
    Ops::template load_pairs<true>(row_end(in, 6, blocks) + first, b.r6, b.i6);
    Ops::template load_pairs<true>(row_end(in, 7, blocks) + first, b.r7, b.i7);
    b.i4 = VSUB(zero, b.i4);
    b.i5 = VSUB(zero, b.i5);
    b.i6 = VSUB(zero, b.i6);
    b.i7 = VSUB(zero, b.i7);
  }

  // pair S of all blocks but the first one, from the canonical to the internal order
  template <int S> static ALWAYS_INLINE(void) load_row(const Vec* in, Vec* out, ptrdiff_t blocks)
  {
    constexpr bool down = S >= 4;
    const Scalar*  row  = down ? row_end(in, S, blocks) - 14 : as_scalars(in + 4 * S * blocks);
    for (ptrdiff_t k = 1; k < blocks; ++k) {
      Vec re, im;
      Ops::template load_pairs<down>(down ? row - 16 * k : row + 16 * k, re, im);
      out[block_vecs * k + 2 * S]     = re;
      out[block_vecs * k + 2 * S + 1] = down ? Vec(VSUB(VZERO(), im)) : im;
    }
  }

  // p - 1, computed on the address: p can be the start of an array, and a pointer before an array
  // is undefined behaviour. load_block8<true> and store_block8<true> do not access what is there.
  static ALWAYS_INLINE(const Vec*) vector_before(const Vec* p)
  {
    return reinterpret_cast<const Vec*>(reinterpret_cast<uintptr_t>(p) - sizeof(Vec));
  }

  static ALWAYS_INLINE(Vec*) vector_before(Vec* p)
  {
    return reinterpret_cast<Vec*>(reinterpret_cast<uintptr_t>(p) - sizeof(Vec));
  }

  // Block k from the array in of the passes, and finalize. In block 0, the edges are in the places
  // of its row 0, so that row is left out. (The pointer to it would be before the array.)
  template <bool First>
  static ALWAYS_INLINE(void) finalize_block(Block& b, const Vec* in, ptrdiff_t k, const Vec* e)
  {
    in += block_vecs * k;
    Ops::template load_block8<First>(vector_before(in), b);
    b.finalize(e + block_twiddles * k);
  }

  // preprocess, and block k to the array out of the passes
  template <bool First>
  static ALWAYS_INLINE(void) preprocess_block(Block& b, Vec* out, ptrdiff_t k, const Vec* e)
  {
    out += block_vecs * k;
    b.preprocess(e + block_twiddles * k);
    Ops::template store_block8<First>(vector_before(out), b);
  }

  // A block writes over the first vector of the block after it. So in place, the blocks run from
  // the last one to the first one.
  static NEVER_INLINE(void) real_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const ptrdiff_t blocks = Ncvec / lanes;
    Edges           edges;
    edges.finalize(as_scalars(in), as_scalars(in + 2 * Ncvec - 1));
    const auto block = [&](ptrdiff_t k) ALWAYS_INLINE_LAMBDA {
      Block b;
      finalize_block<false>(b, in, k, e);
      b.store(out + block_vecs * k);
    };
    if (in == out) {
      for (ptrdiff_t k = blocks - 1; k > 0; --k) block(k);
    } else {
      for (ptrdiff_t k = 1; k < blocks; ++k) block(k);
    }
    Block b;
    finalize_block<true>(b, in, 0, e);
    b.store(out);
    edges.store(out);
  }

  // lines: store whole cache lines (store_ordered_lines)
  static NEVER_INLINE(void) real_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                                  bool lines)
  {
    const ptrdiff_t blocks = Ncvec / lanes;
    assert(in != out);
    Edges edges;
    edges.finalize(as_scalars(in), as_scalars(in + 2 * Ncvec - 1));
    Carry carry = {};
    if (lines) {
      for (ptrdiff_t k = blocks - 1; k > 0; --k) {
        Block b;
        finalize_block<false>(b, in, k, e);
        store_ordered_lines(b, out, k, blocks, carry);
      }
    }
    Block b;
    finalize_block<true>(b, in, 0, e);
    if (lines) {
      store_ordered_lines(b, out, 0, blocks, carry);
    } else {
      store_ordered<true>(b, out, 0, blocks);
      for (ptrdiff_t k = 1; k < blocks; ++k) {
        finalize_block<false>(b, in, k, e);
        store_ordered<false>(b, out, k, blocks);
      }
    }
    edges.store_ordered(out, blocks);
  }

  // In place, block k writes over the last vector of block k - 1, which was read before. The edges
  // come last, because one of them is the last vector of the input.
  static NEVER_INLINE(void) real_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const ptrdiff_t blocks = Ncvec / lanes;
    Edges           edges;
    edges.load(in);
    {
      Block b;
      b.load(in);
      preprocess_block<true>(b, out, 0, e);
    }
    for (ptrdiff_t k = 1; k < blocks; ++k) {
      Block b;
      b.load(in + block_vecs * k);
      preprocess_block<false>(b, out, k, e);
    }
    edges.preprocess(as_scalars(out), as_scalars(out + 2 * Ncvec - 1));
  }

  static NEVER_INLINE(void) real_reorder_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                    const Vec* e)
  {
    const ptrdiff_t blocks = Ncvec / lanes;
    assert(in != out);
    Edges edges;
    edges.load_ordered(in, blocks);
    {
      Block b;
      load_ordered<true>(b, in, 0, blocks);
      preprocess_block<true>(b, out, 0, e);
    }
    for (ptrdiff_t k = 1; k < blocks; ++k) {
      Block b;
      load_ordered<false>(b, in, k, blocks);
      preprocess_block<false>(b, out, k, e);
    }
    edges.preprocess(as_scalars(out), as_scalars(out + 2 * Ncvec - 1));
  }

  // lines: as for real_finalize_reorder
  static ALWAYS_INLINE(void) zreorder(ptrdiff_t blocks, const Vec* in, Vec* out,
                                      Direction direction, bool lines)
  {
    Edges edges;
    if (direction == PFFFT_FORWARD) {
      edges.load(in);
      Block b;
      if (lines) {
        Carry carry = {};
        for (ptrdiff_t k = blocks - 1; k >= 0; --k) {
          b.load(in + block_vecs * k);
          store_ordered_lines(b, out, k, blocks, carry);
        }
      } else {
        b.load(in);
        store_ordered<true>(b, out, 0, blocks);
        for (ptrdiff_t k = 1; k < blocks; ++k) {
          b.load(in + block_vecs * k);
          store_ordered<false>(b, out, k, blocks);
        }
      }
      edges.store_ordered(out, blocks);
    } else {
      edges.load_ordered(in, blocks);
      Block b;
      load_ordered<true>(b, in, 0, blocks);
      b.store(out);
      if (block_vecs * blocks * sizeof(Vec) > 32768) {
        // one row after the other, as in Reorder::zreorder
        load_row<0>(in, out, blocks);
        load_row<1>(in, out, blocks);
        load_row<2>(in, out, blocks);
        load_row<3>(in, out, blocks);
        load_row<4>(in, out, blocks);
        load_row<5>(in, out, blocks);
        load_row<6>(in, out, blocks);
        load_row<7>(in, out, blocks);
      } else {
        for (ptrdiff_t k = 1; k < blocks; ++k) {
          load_ordered<false>(b, in, k, blocks);
          b.store(out + block_vecs * k);
        }
      }
      edges.store(out);
    }
  }
};

}  // namespace

#endif  // PFFFT_FFT_STEPS_STEPS_REAL8_HPP
