// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `RealSteps` for four lanes: the steps finalize and preprocess of the real transforms, with
and without the reordering, and zreorder.

`steps_real.hpp` is the interface of this struct. It explains what the steps compute, and has a
table of the internal order with four lanes. Read it first. `transform.hpp` runs finalize after the
passes of a forward transform, and preprocess before those of a backward one. `short_transform.hpp`
and `reorder.hpp` call functions of this file too. `steps_real8.hpp` has the same functions for
eight lanes.

In the comments, N is the length of the transform, n = N/4 is the length of the transform in each
lane, and X(m) is number m of the spectrum. A block is four vectors of real parts r0 ... r3 and four
vectors of imaginary parts i0 ... i3.

## Where the blocks are in the arrays

On the side of the spectrum, block k is the eight vectors from 8*k on. On the side of the passes,
each lane is in the FFTPACK order, where f(m) is number m of the spectrum of the lane:

    vector 0      re f(0)
    vector 1, 2   re f(1), im f(1)
    vector 3, 4   re f(2), im f(2)
    ...
    last vector   re f(n/2)

Block k consists of f(4k) ... f(4k+3). So it starts at vector 8*k - 1, one vector before its place
on the other side. Block 0 is different. The real numbers f(0) and f(n/2) are the first and the last
vector of the array, and the steps compute with them separately. The code calls these two vectors
`cr` and `ci`, or the edges.

This shift by one vector matters if the input and the output are the same array. Each block then
writes over one input vector of a neighbouring block. The loops in `real_finalize_body()` and
`real_preprocess_body()` take care of that.

## Functions that are inline, and functions that are not

The name of a function that ends in `_body` is that of an inline function. The function with the
same name but without `_body` is a compiled function with the same code. The general transforms call
the compiled one. The functions for the shortest transforms contain the inline one.
`steps_real8.hpp` has no such functions, because the shortest real transforms always have four
lanes.
*/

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

/// The steps of the real transforms for a layout with four lanes.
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

  /**
  Does finalize for one block: transposes it, multiplies it by the twiddles, and combines the four
  lanes.

  @param r0, i0  the first two vectors of the block on the side of the passes: re f(4k) and im
                 f(4k). For block 0, which has no such vectors, they are zero.
  @param rest    the other six vectors of the block, which follow each other in memory
  @param e       the twiddles of the block
  @param out     gets the block of the spectrum, eight vectors
  */
  static ALWAYS_INLINE(void) real_finalize_4x4(Reg r0, Reg i0, const Vec* rest, const Vec* e,
                                               Vec* out)
  {
    Reg r1 = rest[0], i1 = rest[1], r2 = rest[2], i2 = rest[3], r3 = rest[4], i3 = rest[5];
    VTRANSPOSE4(r0, r1, r2, r3);
    VTRANSPOSE4(i0, i1, i2, i3);

    /*
    The twiddles come first. Then each lane is multiplied by this matrix. The results are the rows
    r0 to r3, then i0 to i3:

         r0  r1  r2  r3  i0  i1  i2  i3

        [1   1   1   1   0   0   0   0]   re X(m)
        [1   0  -1   0   0  -1   0   1]   re X(n-m)
        [1   0  -1   0   0   1   0  -1]   re X(n+m)
        [1  -1   1  -1   0   0   0   0]   re X(2n-m)
        [0   0   0   0   1   1   1   1]   im X(m)
        [0  -1   0   1  -1   0   1   0]   im X(n-m)
        [0  -1   0   1   1   0  -1   0]   im X(n+m)
        [0   0   0   0  -1   1  -1   1]   im X(2n-m)

    This is a Fourier transform of length 4, with two of the four results conjugated.
    */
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

  /// Does finalize for a block that is not the first one.
  /// @param k    the number of the block, at least 1. The type is size_t: with an int, GCC makes
  ///             the loop of `real_finalize_reorder_lines()` longer.
  /// @param in   the whole output of the passes. The block starts one vector before `in + 8*k`.
  /// @param e    the twiddles between the lanes, those of all blocks
  /// @param out  gets the block, eight vectors. This is the address of the block, not of the array.
  static ALWAYS_INLINE(void) real_finalize_block(size_t k, const Vec* in, const Vec* e, Vec* out)
  {
    const Vec* block = in + (block_vecs * k - 1);
    real_finalize_4x4(block[0], block[1], block + 2, e + block_twiddles * k, out);
  }

  /**
  Does finalize for block 0. In the lanes 1 to 3, block 0 is like the others. Lane 0 has the results
  for the real numbers f(0) and f(n/2). These are the first and the last vector of the input, `cr`
  and `ci`, with one number per lane. With s = 1/sqrt(2):

                         cr0 cr1 cr2 cr3 ci0 ci1 ci2 ci3

      xr0 = X(0)        [1   1   1   1   0   0   0   0]
      xr1 = re X(N/8)   [0   0   0   0   1   s   0  -s]
      xr2 = re X(N/4)   [1   0  -1   0   0   0   0   0]
      xr3 = re X(3N/8)  [0   0   0   0   1  -s   0   s]
      xi0 = X(N/2)      [1  -1   1  -1   0   0   0   0]
      xi1 = im X(N/8)   [0   0   0   0   0  -s  -1  -s]
      xi2 = im X(N/4)   [0  -1   0   1   0   0   0   0]
      xi3 = im X(3N/8)  [0   0   0   0   0  -s   1  -s]

  X(0) and X(N/2) are real, so they share the place of one complex number: xi0 is X(N/2) and not an
  imaginary part.

  @param Ncvec  the number of complex vectors in the array
  @param in     the whole output of the passes
  @param e      the twiddles between the lanes
  @param out    gets the block, eight vectors. It can be the same address as `in`.

  The function puts the eight numbers into lane 0 of vectors in registers (`VSET_LANE0`). It would
  be slow to store each number into the vector in memory: the next step loads the whole vector, and
  this load would have to wait for the stores (store forwarding, see the glossary).
  */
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

  /// Does finalize for all blocks. The spectrum is in the internal order.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the output of the passes
  /// @param out    gets the spectrum. It can be the same array as `in`.
  /// @param e      the twiddles between the lanes
  static ALWAYS_INLINE(void) real_finalize_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const int blocks = Ncvec / lanes;
    if (in == out) {
      // Each block writes over the first input vector of the next block. So r0 has this vector.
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

  /// The compiled function with the code of `real_finalize_body()`.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the output of the passes
  /// @param out    gets the spectrum. It can be the same array as `in`.
  /// @param e      the twiddles between the lanes
  static NEVER_INLINE(void) real_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    real_finalize_body(Ncvec, in, out, e);
  }

  /**
  Does finalize and stores the spectrum in the canonical order. Each iteration of the loop takes one
  block.

  The canonical order has four parts, each a quarter of the array. Each block writes two vectors to
  each part, so the loop has four output streams. The parts at `a` and `b` go up (`steps_real.hpp`),
  and get the numbers of o[0], o[1] and of o[4], o[5]. The parts at `c` and `d` go down, and are
  written from their end to their start. They get the numbers of o[2], o[3] and of o[6], o[7].

  The numbers of a part that goes down are shifted by one place (`reversed_copy()` has a picture).
  So if a block has the numbers 0 1 2 3, and the next block 4 5 6 7, the vectors in the output are
  [2 1] and [4 3]. The second one needs both blocks. The loop keeps these values for `c` from one
  iteration to the next, and the same for `d`:

      carry_c    the vector [2 1] of the block before. The iteration stores it.
      last_c     the numbers [2 3] of the block before. The iteration needs number 3.
      first_c    the numbers [0 1] of block 0. Number 0 is needed after the loop, for the vector at
                 the start of the part.

  @param blocks  the number of blocks in the array
  @param in      the output of the passes
  @param out     gets the spectrum. Must be another array.
  @param e       the twiddles between the lanes
  @param o       eight vectors. On entry, they have block 0 after finalize. The function uses them
                 for the other blocks.
  */
  static ALWAYS_INLINE(void) real_finalize_reorder_blocks(int blocks, const Vec* in, Vec* out,
                                                          const Vec* e, Vec* o)
  {
    Vec *a = out, *b = out + 4 * blocks;               // these go up
    Vec *c = out + 4 * blocks, *d = out + 8 * blocks;  // these go down, from their ends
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

  /**
  `real_finalize_reorder_blocks()` with two blocks per iteration, so that each output stream gets a
  whole cache line at a time.

  An iteration takes the blocks k and k + 1, where k is odd. So after block 0, the last iteration
  has only one block left. `a` and `b` get two vectors of block k - 1 and two of block k. In `c` and
  `d`, the numbers are shifted by one place against the blocks. So for a line of `c`, an iteration
  needs `carry_c`, `last_c` and block k, and also the first number of block k + 1.
  `real_finalize_reorder_blocks()` explains these variables.

  This function is for the flag `PASS_WHOLE_LINES`, vectors of 16 bytes and an even number of
  blocks.

  @param blocks  the number of blocks in the array
  @param in      the output of the passes
  @param out     gets the spectrum. Must be another array.
  @param e       the twiddles between the lanes
  @param o       eight vectors. On entry, they have block 0 after finalize. The function uses them
                 for the other blocks.
  */
  static ALWAYS_INLINE(void) real_finalize_reorder_lines(int blocks, const Vec* in, Vec* out,
                                                         const Vec* e, Vec* o)
  {
    Vec *a = out, *b = out + 4 * blocks;               // these go up
    Vec *c = out + 4 * blocks, *d = out + 8 * blocks;  // these go down, from their ends
    Reg  a0, a1, b0, b1, first_c, last_c, first_d, last_d;
    INTERLEAVE2(o[0], o[1], a0, a1);
    INTERLEAVE2(o[4], o[5], b0, b1);
    INTERLEAVE2(o[2], o[3], first_c, last_c);
    INTERLEAVE2(o[6], o[7], first_d, last_d);
    Reg carry_c = VSWAPHL(first_c, last_c), carry_d = VSWAPHL(first_d, last_d);
    // k is odd. In the last iteration, k is the last block, and there is no block k + 1.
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

  /// Does finalize for all blocks, and stores the spectrum in the canonical order.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the output of the passes
  /// @param out    gets the spectrum. Must be another array.
  /// @param e      the twiddles between the lanes
  /// @param lines  whether to store whole cache lines (the flag `PASS_WHOLE_LINES`). With
  ///               `L::store_by_pairs` this has no effect: a block has a whole line for each output
  ///               stream there.
  static ALWAYS_INLINE(void) real_finalize_reorder_body(int Ncvec, const Vec* in, Vec* out,
                                                        const Vec* e, [[maybe_unused]] bool lines)
  {
    const int blocks = Ncvec / lanes;
    assert(in != out);
    Reg o[8];
    real_finalize_first_block(Ncvec, in, e, o);

    if constexpr (L::store_by_pairs) {
      // The four parts of the canonical order, with m scalars each. A and B go up, C and D go down.
      // They get the numbers of o[0..1] (A), o[2..3] (C), o[4..5] (B) and o[6..7] (D).
      Scalar *A = as_scalars(out), *C = as_scalars(out + 2 * blocks),
             *B = as_scalars(out + 4 * blocks), *D = as_scalars(out + 6 * blocks);
      const int m = 8 * blocks;
      INTERLEAVE2_TO(o[0], o[1], A);
      INTERLEAVE2_TO(o[4], o[5], B);
      PairMoves<L>::store(o[2], o[3], C, C + m - 2, C + m - 4, C + m - 6);
      PairMoves<L>::store(o[6], o[7], D, D + m - 2, D + m - 4, D + m - 6);
      for (int k = 1; k < blocks; ++k) {
        // the places of number 0 of the block. The numbers 1 to 3 are before it.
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

  /// The compiled function with the code of `real_finalize_reorder_body()`.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the output of the passes
  /// @param out    gets the spectrum. Must be another array.
  /// @param e      the twiddles between the lanes
  /// @param lines  whether to store whole cache lines
  static NEVER_INLINE(void) real_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                                  bool lines)
  {
    real_finalize_reorder_body(Ncvec, in, out, e, lines);
  }

  /**
  Does preprocess for one block: the inverse of `real_finalize_4x4()`, but the results are larger by
  the factor 4.

  @param in     the block of the spectrum, eight vectors in the internal order
  @param e      the twiddles of the block
  @param out    where to store the block for the passes
  @param first  true for block 0. The first two vectors of its result are not stored, because block
                0 has no such vectors on the side of the passes. Then `out` is the place of the
                third vector.
  */
  static ALWAYS_INLINE(void) real_preprocess_4x4(const Vec* in, const Vec* e, Vec* out, bool first)
  {
    /*
    The code multiplies each lane by this matrix. r0 to r3 and i0 to i3 are the real and the
    imaginary parts of the input, that is, of X(m), X(n-m), X(n+m) and X(2n-m):

         r0  r1  r2  r3  i0  i1  i2  i3

        [1   1   1   1   0   0   0   0]   new r0
        [1   0   0  -1   0  -1  -1   0]   new r1
        [1  -1  -1   1   0   0   0   0]   new r2
        [1   0   0  -1   0   1   1   0]   new r3
        [0   0   0   0   1  -1   1  -1]   new i0
        [0  -1   1   0   1   0   0   1]   new i1
        [0   0   0   0   1   1  -1  -1]   new i2
        [0   1  -1   0   1   0   0   1]   new i3

    Then the conjugate twiddles and the transpose follow.
    */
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

  /// Reads lane 0 of block 0, which `real_preprocess_edges()` needs. In place, preprocess writes
  /// over the block, so a caller reads the lane first.
  /// @param block0  block 0 of the spectrum, in the internal order
  /// @param Xr      gets four real parts: X(0), re X(N/8), re X(N/4), re X(3N/8)
  /// @param Xi      gets four numbers: X(N/2), which is real, then im X(N/8), im X(N/4), im X(3N/8)
  static ALWAYS_INLINE(void) real_preprocess_lane0(const Vec* block0, Scalar* Xr, Scalar* Xi)
  {
    for (int q = 0; q < 4; ++q) {
      Xr[q] = as_scalars(block0)[8 * q];
      Xi[q] = as_scalars(block0)[8 * q + 4];
    }
  }

  /**
  Computes the first and the last vector of the output of preprocess, `cr` and `ci`. In the FFTPACK
  order, these are the real numbers f(0) and f(n/2) of each lane. With s = sqrt(2):

           Xr0 Xr1 Xr2 Xr3 Xi0 Xi1 Xi2 Xi3

      cr0 [1   0   2   0   1   0   0   0]
      cr1 [1   0   0   0  -1   0  -2   0]
      cr2 [1   0  -2   0   1   0   0   0]
      cr3 [1   0   0   0  -1   0   2   0]
      ci0 [0   2   0   2   0   0   0   0]
      ci1 [0   s   0  -s   0  -s   0  -s]
      ci2 [0   0   0   0   0  -2   0   2]
      ci3 [0  -s   0   s   0  -s   0  -s]

  @param Xr, Xi  the numbers from `real_preprocess_lane0()`
  @param Ncvec   the number of complex vectors in the array
  @param out     the whole output of preprocess
  */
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

  /// Does preprocess for a block that is not the first one.
  /// @param k    the number of the block, at least 1
  /// @param in   the block of the spectrum, eight vectors. This is the address of the block, not of
  ///             the array.
  /// @param e    the twiddles between the lanes, those of all blocks
  /// @param out  the whole output. The block starts one vector before `out + 8*k`, as in
  ///             `real_finalize_block()`.
  static ALWAYS_INLINE(void) real_preprocess_block(size_t k, const Vec* in, const Vec* e, Vec* out)
  {
    real_preprocess_4x4(in, e + block_twiddles * k, out + (block_vecs * k - 1), false);
  }

  /// Does preprocess for all blocks. The spectrum is in the internal order.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the spectrum
  /// @param out    gets the input of the passes. It can be the same array as `in`.
  /// @param e      the twiddles between the lanes
  ///
  /// In place, a block is loaded before it is stored. One of its vectors goes to the place before
  /// the block. That place had the last vector of the block before, which was read already. The
  /// last vector of the array is stored at the end, by `real_preprocess_edges()`.
  static ALWAYS_INLINE(void) real_preprocess_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const int blocks = Ncvec / lanes;
    Scalar    Xr[4], Xi[4];
    real_preprocess_lane0(in, Xr, Xi);
    real_preprocess_4x4(in, e, out + 1, true);
    for (int k = 1; k < blocks; ++k) real_preprocess_block(k, in + block_vecs * k, e, out);
    real_preprocess_edges(Xr, Xi, Ncvec, out);
  }

  /// The compiled function with the code of `real_preprocess_body()`.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the spectrum
  /// @param out    gets the input of the passes. It can be the same array as `in`.
  /// @param e      the twiddles between the lanes
  static NEVER_INLINE(void) real_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    real_preprocess_body(Ncvec, in, out, e);
  }

  /// Loads four numbers of a part that goes down, for `zreorder_backward_block()`. They are at the
  /// places 4j+4, 4j+3, 4j+2 and 4j+1 of the part. These are the numbers of block `blocks` - 1 - j,
  /// in their order. In block 0, the place 4j+4 would be behind the part. This number is at place 0
  /// instead.
  /// @param j       says which numbers to load: 0 for the last block, `blocks` - 1 for block 0
  /// @param blocks  the number of blocks in the array
  /// @param in      the start of the part, which is a quarter of the array in the canonical order
  /// @param o0, o1  get the real and the imaginary parts
  static ALWAYS_INLINE(void) unreversed_pair(int j, int blocks, const Vec* in, Vec* o0, Vec* o1)
  {
    Reg a = in[2 * j], b = in[2 * j + 1], c = in[j == blocks - 1 ? 0 : 2 * j + 2];
    Reg h0 = VSWAPHL(b, c), g1 = VSWAPHL(a, b);
    UNINTERLEAVE2(h0, g1, *o0, *o1);
  }

  /// Loads one block from a spectrum in the canonical order.
  /// @param k       the number of the block
  /// @param blocks  the number of blocks in the array
  /// @param in      the spectrum in the canonical order
  /// @param blk     gets the block in the internal order, eight vectors
  static ALWAYS_INLINE(void) zreorder_backward_block(int k, int blocks, const Vec* in, Vec* blk)
  {
    if constexpr (L::load_by_pairs) {
      // The four parts of the canonical order, with m scalars each. A and B go up, C and D go down.
      // They have the numbers of blk[0..1] (A), blk[2..3] (C), blk[4..5] (B) and blk[6..7] (D).
      const Scalar *A = as_scalars(in), *C = as_scalars(in + 2 * blocks);
      const Scalar *B = as_scalars(in + 4 * blocks), *D = as_scalars(in + 6 * blocks);
      const int     m = 8 * blocks;
      // The places of number 0 of the block. The numbers 1 to 3 are before it. In block 0, number 0
      // is at the start of the part.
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

  /// Does preprocess for a spectrum in the canonical order.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the spectrum
  /// @param out    gets the input of the passes. Must be another array.
  /// @param e      the twiddles between the lanes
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

  /// The compiled function with the code of `real_reorder_preprocess_body()`.
  /// @param Ncvec  the number of complex vectors in the array
  /// @param in     the spectrum in the canonical order
  /// @param out    gets the input of the passes. Must be another array.
  /// @param e      the twiddles between the lanes
  static NEVER_INLINE(void) real_reorder_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                    const Vec* e)
  {
    real_reorder_preprocess_body(Ncvec, in, out, e);
  }

  /**
  Copies a part of the spectrum that goes down (`steps_real.hpp`), from the internal to the
  canonical order.

  The part has n/2 complex numbers. The function turns the numbers 0 1 2 ... n/2-1 into the order 0
  n/2-1 ... 2 1. For example, with n/2 = 8 numbers in two blocks:

      internal order       block 0: 0 1 2 3      block 1: 4 5 6 7
      canonical order      [0 7] [6 5] [4 3] [2 1]

  In the canonical order, [x y] is one vector with two interleaved complex numbers. The function
  interleaves each block, which gives [0 1] and [2 3], then [4 5] and [6 7]. The macro `VSWAPHL`
  then makes one vector from two neighbours: `VSWAPHL([a b], [c d])` is [c b]. So [0 1] and [2 3]
  give [2 1], then [2 3] and [4 5] give [4 3], and so on. The first vector of the output is made
  last, from [6 7] and [0 1].

  @param N          the number of blocks
  @param in         the first of the two vectors of block 0 that belong to the part: a vector of
                    real parts, then one of imaginary parts
  @param in_stride  the distance between two blocks, in vectors
  @param out        the end of the part in the output. The function writes from there down.
  */
  static void reversed_copy(ptrdiff_t N, const Vec* in, int in_stride, Vec* out)
  {
    Reg first, before;  // the numbers [0 1]; the last two numbers of the block before
    INTERLEAVE2(in[0], in[1], first, before);
    *--out = VSWAPHL(first, before);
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

  /// Copies a part of the spectrum that goes down, from the canonical to the internal order: the
  /// inverse of `reversed_copy()`. In its example, the function reads [0 7] [6 5] [4 3] [2 1], and
  /// writes 4 5 6 7 first, then 0 1 2 3.
  /// @param N           the number of blocks
  /// @param in          the start of the part in the input
  /// @param out         where to write the numbers of the last block: a vector of real parts, then
  ///                    one of imaginary parts
  /// @param out_stride  the distance to the block that is written next, in vectors. It is negative,
  ///                    because the function writes the last block first.
  static void unreversed_copy(ptrdiff_t N, const Vec* in, Vec* out, int out_stride)
  {
    Reg first = *in++, before = first;  // before: the input vector before the next two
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

  /// Copies a spectrum and changes its order. The unnamed last parameter, `lines`, is only for
  /// eight lanes.
  /// @param blocks     the number of blocks in the array
  /// @param in         the spectrum
  /// @param out        the spectrum in the other order. Must be another array.
  /// @param direction  forward: from the internal to the canonical order; backward: the other way
  static ALWAYS_INLINE(void) zreorder(ptrdiff_t blocks, const Vec* in, Vec* out,
                                      Direction direction, bool /* lines */)
  {
    // The canonical order has four parts, each a quarter of the array. A block of eight vectors has
    // two vectors of each part. The parts 0 and 2 go up, 1 and 3 go down. The pointers stream0 to
    // stream3 point to the parts.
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
