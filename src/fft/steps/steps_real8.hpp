// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `RealSteps` for eight lanes: the steps finalize and preprocess of the real transforms, with
and without the reordering, and zreorder.

`steps_real.hpp` is the interface of this struct. It explains what the steps compute, and has a
table of the internal order with eight lanes. Read it first. `transform.hpp` runs finalize after the
passes of a forward transform, and preprocess before those of a backward one. `reorder.hpp` calls
`zreorder()`. `steps_real4.hpp` has the same functions for four lanes.

Real transforms run with eight lanes only if the backend can do that (`L::has_real`). Two backends
for float can: `simd/pf_avx_f32.h` for x86-64, and `simd/pf_rvv_f32.h` for RISC-V with 256-bit
registers. This file needs these functions of the backend:

    load_block8<First>(p, b)     loads eight elements from p on and transposes them into the block
                                 b: r_q and i_q get F_q(m) for eight values of m
    store_block8<First>(p, b)    the inverse. With First = true, both functions leave out the first
                                 element, and p is the address of the second one. load_block8() sets
                                 lane 0 of the results to 0 then.
    store_pairs<Group, Reversed>(p, re, im)
                                 stores eight complex numbers at p, interleaved. If Reversed is
                                 true, lane 7 comes first, and lane 0 is at the highest address.
                                 Group, 0 to 7, does not change the result. GCC needs fewer moves
                                 if the stores of a block have different groups.
    load_pairs<Reversed>(p, re, im)
                                 the inverse
    store_pairs_from1<Group>(p, re, im)
                                 like store_pairs<Group, true>(), but without lane 0
    load_pairs_from1(p, re, im)  the inverse. Lane 0 gets 0.
    shift_in(re, x)              returns the lanes 1 to 7 of re, and then x

## How the steps work

N is the length of the transform, n = N/8 is the length of the transform in each lane, and F_q is
the spectrum of lane q. X is the spectrum of the whole transform:

    X(m + s*n) = sum over q of  u^(q*s) * w^(q*m) * F_q(m)

    m = 0 ... n/2-1,   s and q = 0 ... 7,   w = exp(-2*pi*i/N),   u = exp(-2*pi*i/8)

This is the formula of the complex finalize too. So `CplxBlock` computes the blocks
(`cplx_block8.hpp`). In block k, m is 8k ... 8k+7, and the vectors r_s and i_s have X(m + s*n).

Only m = 0 is different, that is, lane 0 of block 0. F_q(0) and F_q(n/2) are both real, and share
this place. The struct `Edges` computes with these numbers, as scalars. The other functions first
handle the whole block, with useless values in this lane. The edges come last and replace them.

The numbers with s = 4 ... 7 are in the upper half of the spectrum. The internal order has them as
they are. The canonical order has their conjugates instead: X((8-s)*n - m) is the conjugate of X(m +
s*n).

## Where the blocks are in the arrays

On the side of the spectrum, block k is the 16 vectors from 16*k on. On the side of the passes, each
lane is in the FFTPACK order:

    vector 0        re F_q(0), which is real
    vector 1, 2     re F_q(1), im F_q(1)
    vector 3, 4     re F_q(2), im F_q(2)
    ...
    last vector     re F_q(n/2), which is real

So the element m is at the vectors 2m - 1 and 2m, and block k starts at vector 16*k - 1. For block 0
this would be vector -1, which does not exist. The element m = 0 would be the vectors -1 and 0, but
vector 0 belongs to the edges. So the functions for block 0 (`First` = true) leave out this element,
and start at vector 1.

## The names in the code

Some names contain the word row: `row_end()`, `load_row()`, `store_rows_up()`. There, a row is a
part of the canonical order, as the comments call it (`steps_real.hpp`). The template parameter `S`
is always the number s of the vectors r_s and i_s, not the number of the part.
*/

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

/// The steps of the real transforms for a layout with eight lanes.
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

  /**
  The eight complex numbers in lane 0 of block 0: all X(k) whose index is a multiple of n/2.

  In this struct, `s` and `c` are the sine and the cosine of pi/8. So the comments here call the
  number of a pair `re[j]`, `im[j]` j, and the number of a lane t. Pair j is lane 0 of the vectors
  r_j and i_j.

      j = 0           X(0) as re[0], and X(N/2) as im[0]. Both are real.
      j = 1 ... 3     X(j*n)
      j = 4 ... 7     X(j*n + n/2)

  For j = 4 ... 7, X(j*n) would be useless, because it is X(N/2) or the conjugate of one of the
  numbers 1 to 3. So the numbers with the other half of the indices are here. Their indices are
  above N/2, so the canonical order has their conjugates: that of number j is X((8-j)*n - n/2).
  */
  struct Edges
  {
    Scalar re[8], im[8];  ///< the real and the imaginary parts

    static constexpr Scalar h = Scalar(M_SQRT1_2);               ///< 1/sqrt(2)
    static constexpr Scalar c = Scalar(0.92387953251128675613);  ///< cos(pi/8)
    static constexpr Scalar s = Scalar(0.38268343236508977173);  ///< sin(pi/8)

    /// Computes the eight numbers from the output of the passes.
    /// @param first  F_t(0) for the lanes t = 0 ... 7: the first vector
    /// @param last   F_t(n/2) for the lanes t = 0 ... 7: the last vector
    ALWAYS_INLINE(void) finalize(const Scalar* first, const Scalar* last)
    {
      {
        // The Fourier transform of length 8 of the real numbers x_t = F_t(0). The results 0 to 4
        // are X(j*n). The others are conjugates of these.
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
        /*
        The numbers X(j*n + n/2), from the real numbers x_t = F_t(n/2). With z = exp(-i*pi/8) and u
        = exp(-2*pi*i/8):

            X(j*n + n/2) = sum over t of  u^(t*j) * z^t * x_t

        For an even j, the terms t and t + 4 have the same factor u^(t*j). So the code adds these
        two first:

            y_t = z^t * x_t + z^(t+4) * x_(t+4),   t = 0 ... 3

        y1r is the real part of y_1. y1i is its imaginary part with the other sign, and the other
        variables with an i have the other sign too. y_0 is x[0] - i*x[4]. A Fourier transform of
        length 4 of the y_t gives the results for j = 0, 2, 4 and 6. Those for 4 and 6 go to re and
        im as they are. The numbers 5 and 7 are the conjugates of the results for j = 2 and j = 0.
        */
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

    /// The inverse of `finalize()`, but the results are larger by the factor 8.
    /// @param first  gets F_t(0) for the lanes t = 0 ... 7: the first vector of the input of the
    ///               passes
    /// @param last   gets F_t(n/2) for the lanes t = 0 ... 7: the last vector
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

    /// Stores the numbers into a spectrum in the internal order.
    /// @param block0  the start of the spectrum
    ///
    /// This function and the next three have fold expressions instead of loops. GCC would make
    /// vector code of a loop. That code has a scatter store (each lane goes to its own address),
    /// and moves the numbers through the stack.
    ALWAYS_INLINE(void) store(Vec* block0) const
    {
      for_pairs([&](auto S) ALWAYS_INLINE_LAMBDA {
        Scalar* x = as_scalars(block0 + 2 * S.value);
        x[0]      = re[S.value];
        x[lanes]  = im[S.value];
      });
    }

    /// Loads the numbers from a spectrum in the internal order.
    /// @param block0  the start of the spectrum
    ALWAYS_INLINE(void) load(const Vec* block0)
    {
      for_pairs([&](auto S) ALWAYS_INLINE_LAMBDA {
        const Scalar* x = as_scalars(block0 + 2 * S.value);
        re[S.value]     = x[0];
        im[S.value]     = x[lanes];
      });
    }

    /// Stores the numbers into a spectrum in the canonical order. Their places are n/2 numbers
    /// apart, which is 16 * `blocks` scalars.
    /// @param out     the start of the spectrum
    /// @param blocks  the number of blocks in the array
    ALWAYS_INLINE(void) store_ordered(Vec* out, ptrdiff_t blocks) const
    {
      for_pairs([&](auto S) ALWAYS_INLINE_LAMBDA {
        Scalar* x = as_scalars(out) + place<S.value> * (16 * blocks);
        x[0]      = re[S.value];
        x[1]      = S.value < 4 ? im[S.value] : -im[S.value];
      });
    }

    /// Loads the numbers from a spectrum in the canonical order.
    /// @param in      the start of the spectrum
    /// @param blocks  the number of blocks in the array
    ALWAYS_INLINE(void) load_ordered(const Vec* in, ptrdiff_t blocks)
    {
      for_pairs([&](auto S) ALWAYS_INLINE_LAMBDA {
        const Scalar* x = as_scalars(in) + place<S.value> * (16 * blocks);
        re[S.value]     = x[0];
        im[S.value]     = S.value < 4 ? x[1] : -x[1];
      });
    }

  private:
    /// The place of number `S` in the canonical order, in units of n/2 complex numbers. The numbers
    /// 0 to 7 have the places 0, 2, 4, 6, 7, 5, 3, 1.
    template <int S> static constexpr int place = S < 4 ? 2 * S : 15 - 2 * S;

    /// Calls a function for each of the eight pairs `re[j]`, `im[j]`, one after the other.
    /// @tparam Call  the type of the function
    /// @param call   the function. Its argument is j, 0 to 7, as a `std::integral_constant`.
    template <class Call> static ALWAYS_INLINE(void) for_pairs(const Call& call)
    {
      call_with<0, 1, 2, 3, 4, 5, 6, 7>(call);
    }

    /// Calls a function for each number of a list. Only `for_pairs()` uses this.
    /// @tparam S     the numbers
    /// @tparam Call  the type of the function
    /// @param call   the function, as for `for_pairs()`
    template <int... S, class Call> static ALWAYS_INLINE(void) call_with(const Call& call)
    {
      (call(std::integral_constant<int, S>{}), ...);
    }
  };

  /*
  How the functions below reach the canonical order. Cut it into eight equal parts of n/2 complex
  numbers. The vectors r_s and i_s of all blocks have the numbers of one part (steps_real.hpp has a
  table):

  - For s = 0 ... 3 this is part 2s, which goes up: X(m + s*n) is at the place m + s*n of the array.
  - For s = 4 ... 7 this is part 15 - 2s, which goes down and has the conjugates: that of X(m + s*n)
    is at the place (8-s)*n - m of the array. The part ends before the place (8-s)*n, so this is m
    places before its end.

  In the second case, m = 0 is a problem. Its place is the first one behind the part. For s = 5 ...
  7, that is the first place of the next part, and belongs to another number. store_ordered() writes
  a wrong number there, and the edges, which come last, correct it. But for s = 4, this place is
  behind the end of the array. So store_ordered() and load_ordered() have code of their own for s =
  4 in block 0. store_ordered_lines() does not need that: it never stores lane 0 of block 0 in a
  part that goes down.
  */

  /// The end of a part of the canonical order that goes down. For s = 4 this is the end of the
  /// array.
  /// @param x       the start of the spectrum
  /// @param s       4 ... 7. The part is the one with the numbers of r_s and i_s.
  /// @param blocks  the number of blocks in the array
  /// @returns the address behind the last number of the part
  static ALWAYS_INLINE(Scalar*) row_end(Vec* x, int s, ptrdiff_t blocks)
  {
    return as_scalars(x) + 32 * (8 - s) * blocks;
  }

  /// `row_end()` for a spectrum that is only read.
  /// @param x       the start of the spectrum
  /// @param s       4 ... 7
  /// @param blocks  the number of blocks in the array
  /// @returns the address behind the last number of the part
  static ALWAYS_INLINE(const Scalar*) row_end(const Vec* x, int s, ptrdiff_t blocks)
  {
    return as_scalars(x) + 32 * (8 - s) * blocks;
  }

  /// Stores the vectors r_s and i_s of a block for s = 0 ... 3 in the canonical order. These are
  /// the parts that go up.
  /// @tparam Whole     as for `store_ordered()`
  /// @tparam AnyBlock  as for `store_ordered()`
  /// @param b       the block
  /// @param out     the start of the spectrum
  /// @param k       the number of the block
  /// @param blocks  the number of blocks in the array
  template <bool Whole, class AnyBlock>
  static ALWAYS_INLINE(void) store_rows_up(const AnyBlock& b, Vec* out, ptrdiff_t k,
                                           ptrdiff_t blocks)
  {
    Scalar* row = as_scalars(out + 2 * k);  // for s = 0. The next s is n numbers later.
    Ops::template store_pairs<0, false, Whole>(row, b.r0, b.i0);
    Ops::template store_pairs<1, false, Whole>(row + 32 * blocks, b.r1, b.i1);
    Ops::template store_pairs<2, false, Whole>(row + 64 * blocks, b.r2, b.i2);
    Ops::template store_pairs<3, false, Whole>(row + 96 * blocks, b.r3, b.i3);
  }

  /// Stores a block in the canonical order. In block 0, lane 0 gets wrong numbers:
  /// `Edges::store_ordered()` has to follow.
  /// @tparam First     true for block 0, else false
  /// @tparam Whole     true for a loop that only moves numbers, see `store_pairs()` in
  /// simd/pf_ops.h
  /// @tparam AnyBlock  `Block`, or `StoredBlock` for a block that stays in memory
  /// @param b       the block
  /// @param out     the start of the spectrum
  /// @param k       the number of the block
  /// @param blocks  the number of blocks in the array
  template <bool First, bool Whole = false, class AnyBlock>
  static ALWAYS_INLINE(void) store_ordered(const AnyBlock& b, Vec* out, ptrdiff_t k,
                                           ptrdiff_t blocks)
  {
    store_rows_up<Whole>(b, out, k, blocks);
    // from the end of a part to lane 7 of the block, which is the first of the eight numbers in
    // memory
    const ptrdiff_t first    = -16 * k - 14;
    const Reg       zero     = VZERO();
    Scalar* const   last_row = row_end(out, 4, blocks) + first;
    // in block 0, the array ends where lane 0 would go
    if constexpr (First) Ops::template store_pairs_from1<4>(last_row, b.r4, VSUB(zero, b.i4));
    else Ops::template store_pairs<4, true, Whole>(last_row, b.r4, VSUB(zero, b.i4));
    Ops::template store_pairs<5, true, Whole>(row_end(out, 5, blocks) + first, b.r5,
                                              VSUB(zero, b.i5));
    Ops::template store_pairs<6, true, Whole>(row_end(out, 6, blocks) + first, b.r6,
                                              VSUB(zero, b.i6));
    Ops::template store_pairs<7, true, Whole>(row_end(out, 7, blocks) + first, b.r7,
                                              VSUB(zero, b.i7));
  }

  /// What `store_ordered_lines()` keeps from one block for the next call: lane 0 of the vectors r_s
  /// and i_s for s = 4 ... 7, with the sign of the canonical order.
  struct Carry
  {
    Scalar re[4], im[4];  ///< the real and the imaginary parts
  };

  /// Stores one whole cache line of a part that goes down: the lanes 1 to 7 of a block, and lane 0
  /// of the block after it.
  /// @tparam S      the number s of the vectors r_s and i_s, 4 ... 7
  /// @tparam Whole  as for `store_ordered()`
  /// @param line    the line, 8 complex numbers
  /// @param re, im  the vectors r_s and i_s of the block, i_s with the sign of the canonical order
  /// @param carry   has lane 0 of the block after this one, and gets lane 0 of this block
  template <int S, bool Whole>
  static ALWAYS_INLINE(void) store_line_down(Scalar* line, Vec re, Vec im, Carry& carry)
  {
    const Scalar re0 = re[0], im0 = im[0];
    Ops::template store_pairs<S, true, Whole>(line, Ops::shift_in(re, carry.re[S - 4]),
                                              Ops::shift_in(im, carry.im[S - 4]));
    carry.re[S - 4] = re0;
    carry.im[S - 4] = im0;
  }

  /**
  Stores a block in the canonical order, always 64 bytes of a part at once. If `out` is aligned to
  64 bytes, these are whole cache lines, and then this is faster if the array is larger than the L1
  data cache. With another alignment, the results are the same.

  In a part that goes up, each block has 64 bytes anyway (`store_rows_up()`). In a part that goes
  down, a line has the numbers m = 8k+1 ... 8k+8. These are the lanes 1 to 7 of block k, and lane 0
  of block k+1. So `store_ordered()` writes each line in two calls, and the line can leave the cache
  between the two. This function writes the line in one call. It takes lane 0 of block k+1 from
  `carry`, and puts lane 0 of block k there. So the caller has to go through the blocks from the
  last one to block 0.

  @tparam Whole     as for `store_ordered()`
  @tparam AnyBlock  as for `store_ordered()`
  @param b       the block
  @param out     the start of the spectrum
  @param k       the number of the block
  @param blocks  the number of blocks in the array
  @param carry   the numbers from the call before. For the last block, any numbers: they go to the
                 first place of each part that goes down. `Edges::store_ordered()` has to follow,
                 and corrects these places.
  */
  template <bool Whole = false, class AnyBlock>
  static ALWAYS_INLINE(void) store_ordered_lines(const AnyBlock& b, Vec* out, ptrdiff_t k,
                                                 ptrdiff_t blocks, Carry& carry)
  {
    store_rows_up<Whole>(b, out, k, blocks);
    // from the end of a part to the line with the lanes 1 to 7 of the block
    const ptrdiff_t first = -16 * k - 16;
    const Reg       zero  = VZERO();
    store_line_down<4, Whole>(row_end(out, 4, blocks) + first, b.r4, VSUB(zero, b.i4), carry);
    store_line_down<5, Whole>(row_end(out, 5, blocks) + first, b.r5, VSUB(zero, b.i5), carry);
    store_line_down<6, Whole>(row_end(out, 6, blocks) + first, b.r6, VSUB(zero, b.i6), carry);
    store_line_down<7, Whole>(row_end(out, 7, blocks) + first, b.r7, VSUB(zero, b.i7), carry);
  }

  /// Loads a block from the canonical order. In block 0, lane 0 gets useless numbers.
  /// @tparam First  true for block 0, else false
  /// @param b       gets the block
  /// @param in      the start of the spectrum
  /// @param k       the number of the block
  /// @param blocks  the number of blocks in the array
  template <bool First>
  static ALWAYS_INLINE(void) load_ordered(Block& b, const Vec* in, ptrdiff_t k, ptrdiff_t blocks)
  {
    const Scalar* row = as_scalars(in + 2 * k);
    Ops::template load_pairs<false>(row, b.r0, b.i0);
    Ops::template load_pairs<false>(row + 32 * blocks, b.r1, b.i1);
    Ops::template load_pairs<false>(row + 64 * blocks, b.r2, b.i2);
    Ops::template load_pairs<false>(row + 96 * blocks, b.r3, b.i3);
    // as in store_ordered()
    const ptrdiff_t     first    = -16 * k - 14;
    const Reg           zero     = VZERO();
    const Scalar* const last_row = row_end(in, 4, blocks) + first;
    if constexpr (First) Ops::load_pairs_from1(last_row, b.r4, b.i4);
    else Ops::template load_pairs<true>(last_row, b.r4, b.i4);
    Ops::template load_pairs<true>(row_end(in, 5, blocks) + first, b.r5, b.i5);
    Ops::template load_pairs<true>(row_end(in, 6, blocks) + first, b.r6, b.i6);
    Ops::template load_pairs<true>(row_end(in, 7, blocks) + first, b.r7, b.i7);
    b.i4 = VSUB(zero, b.i4);
    b.i5 = VSUB(zero, b.i5);
    b.i6 = VSUB(zero, b.i6);
    b.i7 = VSUB(zero, b.i7);
  }

  /// Loads the vectors r_s and i_s of one block from the canonical order, and stores them in the
  /// internal order.
  /// @tparam S      the number s of the vectors r_s and i_s, 0 ... 7
  /// @param in      the start of the spectrum
  /// @param out     the start of the spectrum in the internal order
  /// @param k       the number of the block, not 0
  /// @param blocks  the number of blocks in the array
  template <int S>
  static ALWAYS_INLINE(void) load_vectors(const Vec* in, Vec* out, ptrdiff_t k, ptrdiff_t blocks)
  {
    constexpr bool down = S >= 4;
    const Scalar*  row  = down ? row_end(in, S, blocks) - 14 : as_scalars(in + 4 * S * blocks);
    Vec            re, im;
    Ops::template load_pairs<down>(down ? row - 16 * k : row + 16 * k, re, im);
    out[block_vecs * k + 2 * S]     = re;
    out[block_vecs * k + 2 * S + 1] = down ? Vec(VSUB(VZERO(), im)) : im;
  }

  /// Loads one part of a spectrum in the canonical order, and stores it in the internal order: the
  /// vectors r_s and i_s of all blocks except block 0.
  /// @tparam S      the number s of the vectors r_s and i_s, 0 ... 7. They have the numbers of part
  ///                2s, or of part 15 - 2s if s is 4 or more.
  /// @param in      the start of the spectrum
  /// @param out     the start of the spectrum in the internal order
  /// @param blocks  the number of blocks in the array
  template <int S> static ALWAYS_INLINE(void) load_row(const Vec* in, Vec* out, ptrdiff_t blocks)
  {
    for (ptrdiff_t k = 1; k < blocks; ++k) load_vectors<S>(in, out, k, blocks);
  }

  /// The address where the backend functions for a block start, on the side of the passes. For
  /// block 0, this is vector 1, because these functions leave out the first element.
  ///
  /// The address is always inside the array. It is computed as an integer for Clang. In the
  /// functions for the shortest transforms, the array is a local one. If Clang sees which vectors
  /// finalize loads, it keeps them in registers and takes the halves out of these. That is slower
  /// than a store and two loads.
  /// @tparam First  true for block 0, else false
  /// @param array   the input or the output of the passes
  /// @param k       the number of the block
  /// @returns the address
  template <bool First> static ALWAYS_INLINE(uintptr_t) block_start(const Vec* array,
                                                                    [[maybe_unused]] ptrdiff_t k)
  {
    if constexpr (First) return reinterpret_cast<uintptr_t>(array) + sizeof(Vec);
    else return reinterpret_cast<uintptr_t>(array + block_vecs * k) - sizeof(Vec);
  }

  /// Loads a block from the output of the passes, and does finalize. In block 0, the results in
  /// lane 0 are useless: `Edges` has the right ones.
  /// @tparam First  true for block 0, else false
  /// @param b       gets the block
  /// @param in      the whole output of the passes. The block starts one vector before `in + 16*k`.
  /// @param k       the number of the block
  /// @param e       the twiddles between the lanes, those of all blocks
  template <bool First>
  static ALWAYS_INLINE(void) finalize_block(Block& b, const Vec* in, ptrdiff_t k, const Vec* e)
  {
    Ops::template load_block8<First>(reinterpret_cast<const Vec*>(block_start<First>(in, k)), b);
    b.finalize(e + block_twiddles * k);
  }

  /// Does preprocess for a block, and stores it as input for the passes.
  /// @tparam First  true for block 0, else false. In block 0, the function leaves out the element m
  ///                = 0: its first vector would be before the array, and its second one belongs to
  ///                the edges.
  /// @tparam Short  true in a function for a short length, see `real_preprocess_body()`
  /// @param b       the block. The function changes it.
  /// @param out     the whole input of the passes. The block starts one vector before `out + 16*k`.
  /// @param k       the number of the block
  /// @param e       the twiddles between the lanes, those of all blocks
  template <bool First, bool Short>
  static ALWAYS_INLINE(void) preprocess_block(Block& b, Vec* out, ptrdiff_t k, const Vec* e)
  {
    b.preprocess(e + block_twiddles * k);
    if constexpr (Short && First) {
      alignas(Ops::stack_align) Vec rows[block_vecs];
      b.template store_transposed<BlockStore::whole>(rows);
      // Single assignments and no loop: GCC 11 to 13 make a slow `rep movsq` of a loop.
      out[1] = rows[2], out[2] = rows[3];
      out[3] = rows[4], out[4] = rows[5];
      out[5] = rows[6], out[6] = rows[7];
      out[7] = rows[8], out[8] = rows[9];
      out[9] = rows[10], out[10] = rows[11];
      out[11] = rows[12], out[12] = rows[13];
      out[13] = rows[14], out[14] = rows[15];
    } else if constexpr (Short) {
      b.template store_transposed<BlockStore::whole>(out + block_vecs * k - 1);
    } else Ops::template store_block8<First>(reinterpret_cast<Vec*>(block_start<First>(out, k)), b);
  }

  /// Computes the two vectors of the edges for the input of the passes, and stores them.
  /// @tparam Short  true in a function for a short length, see `real_preprocess_body()`
  /// @param edges   the edges
  /// @param first   gets F_q(0): the first vector of the array
  /// @param last    gets F_q(n/2): the last vector of the array
  template <bool Short>
  static ALWAYS_INLINE(void) preprocess_edges(const Edges& edges, Vec* first, Vec* last)
  {
    if constexpr (Short) {
      Scalar x[lanes], y[lanes];
      edges.preprocess(x, y);
      *first = Vec{x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]};
      *last  = Vec{y[0], y[1], y[2], y[3], y[4], y[5], y[6], y[7]};
    } else edges.preprocess(as_scalars(first), as_scalars(last));
  }

  /// Does finalize. The spectrum is in the internal order.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the output of the passes
  /// @param out    gets the spectrum. It can be the same array as `in`.
  /// @param e      the twiddles between the lanes
  ///
  /// Each block writes over the first input vector of the block after it. So if `in` and `out` are
  /// the same array, the function goes through the blocks from the last one to block 0.
  static ALWAYS_INLINE(void) real_finalize_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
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

  /// The compiled function with the code of `real_finalize_body()`.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the output of the passes
  /// @param out    gets the spectrum. It can be the same array as `in`.
  /// @param e      the twiddles between the lanes
  static PF_ALIGN_STACK NEVER_INLINE(void) real_finalize(int Ncvec, const Vec* in, Vec* out,
                                                         const Vec* e)
  {
    real_finalize_body(Ncvec, in, out, e);
  }

  /// Does finalize and stores the spectrum in the canonical order.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the output of the passes
  /// @param out    gets the spectrum. Must be another array.
  /// @param e      the twiddles between the lanes
  /// @param lines  whether to store whole cache lines, by `store_ordered_lines()`
  static ALWAYS_INLINE(void) real_finalize_reorder_body(int Ncvec, const Vec* in, Vec* out,
                                                        const Vec* e, bool lines)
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

  /// The compiled function with the code of `real_finalize_reorder_body()`.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the output of the passes
  /// @param out    gets the spectrum. Must be another array.
  /// @param e      the twiddles between the lanes
  /// @param lines  whether to store whole cache lines
  static PF_ALIGN_STACK NEVER_INLINE(void) real_finalize_reorder(int Ncvec, const Vec* in, Vec* out,
                                                                 const Vec* e, bool lines)
  {
    real_finalize_reorder_body(Ncvec, in, out, e, lines);
  }

  /**
  Does preprocess for a spectrum in the internal order.

  In place, each block writes over the last vector of the block before it, which was read already.
  The edges are stored at the end, because one of them is the last vector of the input.

  @tparam Short  true in the functions of `ShortTransform`. There, the first pass loads the vectors
                 right after this step has stored them. A load of a whole vector has to wait if the
                 parts of the vector were stored one by one (see "store forwarding" in
                 docs/glossary.md). So the step stores whole vectors.
  @param Ncvec   the number of complex vectors in the array
  @param in      the spectrum
  @param out     gets the input of the passes. It can be the same array as `in`.
  @param e       the twiddles between the lanes
  */
  template <bool Short = false>
  static ALWAYS_INLINE(void) real_preprocess_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const ptrdiff_t blocks = Ncvec / lanes;
    Edges           edges;
    edges.load(in);
    {
      Block b;
      b.load(in);
      preprocess_block<true, Short>(b, out, 0, e);
    }
    for (ptrdiff_t k = 1; k < blocks; ++k) {
      Block b;
      b.load(in + block_vecs * k);
      preprocess_block<false, Short>(b, out, k, e);
    }
    preprocess_edges<Short>(edges, out, out + 2 * Ncvec - 1);
  }

  /// The compiled function with the code of `real_preprocess_body()`.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the spectrum
  /// @param out    gets the input of the passes. It can be the same array as `in`.
  /// @param e      the twiddles between the lanes
  static PF_ALIGN_STACK NEVER_INLINE(void) real_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                           const Vec* e)
  {
    real_preprocess_body(Ncvec, in, out, e);
  }

  /// Does preprocess for a spectrum in the canonical order.
  /// @tparam Short  as for `real_preprocess_body()`
  /// @param Ncvec   the number of complex vectors in the array
  /// @param in      the spectrum
  /// @param out     gets the input of the passes. Must be another array.
  /// @param e       the twiddles between the lanes
  template <bool Short = false>
  static ALWAYS_INLINE(void) real_reorder_preprocess_body(int Ncvec, const Vec* in, Vec* out,
                                                          const Vec* e)
  {
    const ptrdiff_t blocks = Ncvec / lanes;
    assert(in != out);
    Edges edges;
    edges.load_ordered(in, blocks);
    {
      Block b;
      load_ordered<true>(b, in, 0, blocks);
      preprocess_block<true, Short>(b, out, 0, e);
    }
    for (ptrdiff_t k = 1; k < blocks; ++k) {
      Block b;
      load_ordered<false>(b, in, k, blocks);
      preprocess_block<false, Short>(b, out, k, e);
    }
    preprocess_edges<Short>(edges, out, out + 2 * Ncvec - 1);
  }

  /// The compiled function with the code of `real_reorder_preprocess_body()`.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the spectrum
  /// @param out    gets the input of the passes. Must be another array.
  /// @param e      the twiddles between the lanes
  static PF_ALIGN_STACK NEVER_INLINE(void) real_reorder_preprocess(int Ncvec, const Vec* in,
                                                                   Vec* out, const Vec* e)
  {
    real_reorder_preprocess_body(Ncvec, in, out, e);
  }

  /// A block of a spectrum in the internal order that stays in memory. It has the members of
  /// `Block`, so `store_ordered()` and `store_ordered_lines()` can take it instead. They load each
  /// vector when they need it.
  struct StoredBlock
  {
    const Vec &r0, &i0, &r1, &i1, &r2, &i2, &r3, &i3, &r4, &i4, &r5, &i5, &r6, &i6, &r7, &i7;
  };

  /// Copies a spectrum and changes its order.
  /// @param blocks     the number of blocks in the array
  /// @param in         the spectrum
  /// @param out        the spectrum in the other order. Must be another array.
  /// @param direction  forward: from the internal to the canonical order; backward: the other way
  /// @param lines      forward: whether to store whole cache lines, by `store_ordered_lines()`;
  ///                   backward: not used
  ///
  /// The loops load two vectors, store them, and then load the next two. If they loaded a whole
  /// block first, GCC would change the order of the stores. The two stores to a cache line would
  /// not follow each other, which is slow if the array is not in the L1 cache (docs/tuning.md).
  /// RISC-V has loops with whole blocks, because only these were measured there.
  static ALWAYS_INLINE(void) zreorder(ptrdiff_t blocks, const Vec* in, Vec* out,
                                      Direction direction, bool lines)
  {
    const auto block = [&](ptrdiff_t k) ALWAYS_INLINE_LAMBDA {
      const Vec* x = in + block_vecs * k;
      if constexpr (L::interleaved_access) {
        Block b;
        b.load(x);
        return b;
      } else
        return StoredBlock{x[0], x[1], x[2],  x[3],  x[4],  x[5],  x[6],  x[7],
                           x[8], x[9], x[10], x[11], x[12], x[13], x[14], x[15]};
    };
    Edges edges;
    if (direction == PFFFT_FORWARD) {
      edges.load(in);
      if (lines) {
        Carry carry = {};
        for (ptrdiff_t k = blocks - 1; k >= 0; --k)
          store_ordered_lines<true>(block(k), out, k, blocks, carry);
      } else {
        store_ordered<true, true>(block(0), out, 0, blocks);
        for (ptrdiff_t k = 1; k < blocks; ++k) store_ordered<false, true>(block(k), out, k, blocks);
      }
      edges.store_ordered(out, blocks);
    } else {
      edges.load_ordered(in, blocks);
      Block b;
      load_ordered<true>(b, in, 0, blocks);
      b.store(out);
      if constexpr (L::interleaved_access) {
        // The loop in the else branch reads all eight parts at the same time. Reading one part
        // after the other is faster for arrays of more than 32 KiB. The limit is a constant and not
        // a threshold of the tuning, because only one of these CPUs was measured (docs/tuning.md).
        if (block_vecs * blocks * sizeof(Vec) > 32768) {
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
      } else {
        for (ptrdiff_t k = 1; k < blocks; ++k) {
          load_vectors<0>(in, out, k, blocks);
          load_vectors<1>(in, out, k, blocks);
          load_vectors<2>(in, out, k, blocks);
          load_vectors<3>(in, out, k, blocks);
          load_vectors<4>(in, out, k, blocks);
          load_vectors<5>(in, out, k, blocks);
          load_vectors<6>(in, out, k, blocks);
          load_vectors<7>(in, out, k, blocks);
        }
      }
      edges.store(out);
    }
  }
};

}  // namespace

#endif  // PFFFT_FFT_STEPS_STEPS_REAL8_HPP
