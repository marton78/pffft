// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `CplxSteps`: the loops over all blocks of a complex transform, for the steps between the
passes and the spectrum.

`transform.hpp` runs these steps for the complex transforms with four or eight lanes.
`short_transform.hpp` has its own functions for the shortest transforms, and uses the `_body`
functions of this file. `cplx_block.hpp` explains what the steps compute, what a block is, and the
two orders of a spectrum. `CplxBlock` does the work for one block (`cplx_block4.hpp`,
`cplx_block8.hpp`).

    cplx_finalize             after the passes of a forward transform
    cplx_finalize_reorder     the same, with the spectrum in the canonical order
    cplx_preprocess           before the passes of a backward transform
    cplx_reorder_preprocess   the same, for a spectrum in the canonical order
    zreorder                  only the reordering, for pffft_zreorder()
    split_cplx_last           the last step of a split transform
    split_cplx_last_composed  the same, if one sweep does all levels of the split

`cplx_finalize_reorder()` and `cplx_reorder_preprocess()` do two steps in one sweep over the data:
they reorder each block right after its finalize, or right before its preprocess. The results are
the same as with two sweeps.

An element of the passes is a vector of real parts and a vector of imaginary parts. A transform with
v lanes has N/v elements. The code calls this number `Ncvec`. A block has v elements, so there are
`Ncvec / lanes` blocks.

The input and the output must be different arrays. Only `cplx_preprocess()` and
`cplx_preprocess_body()` can also work in place.

A function with a name ending in `_body` is always inlined. For each of them, there is a function
whose name does not have this ending. It is never inlined, and only calls the `_body` function. The
general transforms call this one, so they share one compiled function.
*/

#ifndef PFFFT_FFT_STEPS_STEPS_COMPLEX_HPP
#define PFFFT_FFT_STEPS_STEPS_COMPLEX_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "../passes/passes.hpp"
#include "../split.hpp"
#include "cplx_block.hpp"
#include "cplx_block4.hpp"
#include "cplx_block8.hpp"
#include "pair_access.hpp"

#include <cassert>
#include <cstddef>

namespace {

/// How often the compiler unrolls the loop over the lanes in `CplxSteps::zreorder()`. With 8, the
/// loop disappears.
///
/// In the backends for double with NEON and WebAssembly, a vector takes two registers. There, the
/// loop stays as it is, because long transforms would be slower with an unrolled loop
/// (docs/tuning.md).
///
/// The constant is outside of the struct, because GCC does not accept a constant of a template in
/// the pragma.
constexpr int reorder_unroll = PF_OPS_ARITHMETIC == PF_ARITHMETIC_HALVES ? 1 : 8;

/**
The steps of the complex transforms.

The steps read the elements 0, 1, 2 and so on, in this order. But a split transform stores them in
another order. So the loops get the elements from a cursor, which knows where they are: `get()`
returns the address of the current element, and `advance()` goes to the next one. There are three
types of cursors: `ArrayCursor`, `BlockCursor` and `LeafCursor`.

@tparam L      the layout, with four or eight lanes
@tparam Short  whether the steps are for the shortest transforms (`short_transform.hpp`). These load
               the vectors again right after a step has stored them. A load of a whole vector must
               then not need the data of two smaller stores, because it would have to wait for both
               (see "store forwarding" in docs/glossary.md). So these steps store whole vectors.
*/
template <class L, bool Short = false> struct CplxSteps
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;
  using Block  = CplxBlock<L>;

  static constexpr int lanes          = L::lanes;
  static constexpr int block_vecs     = L::block_vecs;
  static constexpr int block_twiddles = L::block_twiddles;

  /// The cursor for elements that follow each other in an array. All transforms that are not split
  /// use this one.
  struct ArrayCursor
  {
    /// The current element.
    const Vec* src;

    /// @returns the current element: a vector of real parts, then a vector of imaginary parts
    ALWAYS_INLINE(const Vec*) get() const { return src; }

    /// Goes to the next element.
    ALWAYS_INLINE(void) advance() { src += 2; }
  };

  /**
  The cursor for a split transform whose elements are in `p` blocks of `M` elements. (These are the
  blocks of the split, not the blocks of a step.)

  Element K is element K/p of block K % p. For example, with p = 3:

      block 0:  elements 0, 3, 6, ...
      block 1:  elements 1, 4, 7, ...
      block 2:  elements 2, 5, 8, ...
  */
  struct BlockCursor
  {
    /// The current element, in block `j`.
    const Vec* src;
    int        p, M;   ///< the number of blocks, and their length in elements
    int        j = 0;  ///< the block with the current element

    /// @returns the current element: a vector of real parts, then a vector of imaginary parts
    ALWAYS_INLINE(const Vec*) get() const { return src; }

    /// Goes to the next element, which is in the next block.
    ALWAYS_INLINE(void) advance()
    {
      if (++j < p) src += 2 * size_t(M);
      else {
        // from the last block back to the first one, and there to the next element
        j    = 0;
        src -= 2 * (size_t(p - 1) * M - 1);
      }
    }
  };

  /// The cursor for a composed split transform, whose elements are in the leaf blocks. `SplitPos`
  /// computes where (`split.hpp`).
  struct LeafCursor
  {
    /// The start of the array.
    const Vec* src;

    /// The place of the current element, counted in elements from the start of the array.
    SplitPos& pos;

    /// @returns the current element: a vector of real parts, then a vector of imaginary parts
    ALWAYS_INLINE(const Vec*) get() const { return src + 2 * pos.off; }

    /// Goes to the next element.
    ALWAYS_INLINE(void) advance() { pos.next(); }
  };

  /// Does finalize for all blocks. This is the loop of all functions that do finalize with four
  /// lanes. `cplx_finalize_eight_lanes()` has the loop for eight lanes.
  /// @tparam Step    the number of blocks per iteration. More than 1 is possible only with
  ///                 `reorder`.
  /// @tparam Cursor  the type of the cursor
  /// @param cursor   gives the elements of the output of the passes
  /// @param blocks   the number of blocks, a multiple of `Step`
  /// @param out      the spectrum
  /// @param e        the twiddles between the lanes (`Setup::e`)
  /// @param reorder  whether the spectrum is in the canonical order, else it is in the internal one
  template <int Step, class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_loop(Cursor& cursor, int blocks, Vec* out, const Vec* e,
                                                bool reorder)
  {
    static_assert(lanes == 4, "This loop is for four lanes only.");
    assert(Step == 1 || reorder);
    const auto ordered = Block::ordered_output(out, blocks);
    for (int k = 0; k < blocks; k += Step) {
      // The blocks after finalize. Although x is an array, the compilers can keep the vectors in
      // registers: the indices are constants once the inner loops are unrolled. A memcpy from x
      // would need x in memory (see below).
      Reg x[Step][block_vecs];
      for (int s = 0; s < Step; ++s) {
        Block block;
        block.load_finalized(cursor, e + block_twiddles * (k + s));
        block.store(x[s]);
      }
      if (reorder) {
        // One stream after the other, so that a stream gets the numbers of all Step blocks at once.
        // CplxBlock has no function for these stores with four lanes, for the same reason as for
        // the loads in cplx_reorder_preprocess_body().
        for (int j = 0; j < Step; ++j) INTERLEAVE2_TO(x[j][0], x[j][1], ordered.s0 + 2 * (k + j));
        for (int j = 0; j < Step; ++j) INTERLEAVE2_TO(x[j][2], x[j][3], ordered.s1 + 2 * (k + j));
        for (int j = 0; j < Step; ++j) INTERLEAVE2_TO(x[j][4], x[j][5], ordered.s2 + 2 * (k + j));
        for (int j = 0; j < Step; ++j) INTERLEAVE2_TO(x[j][6], x[j][7], ordered.s3 + 2 * (k + j));
      } else {
        Vec* to = out + block_vecs * k;
        if constexpr (Short) {
          // Not a loop as in the else branch: GCC would turn it into a memcpy. Then x would be in
          // memory, and the memcpy would load more than one vector at once. Such a load has to wait
          // for the stores into x. For the shortest transforms, this is too slow.
          Block block;
          block.load(x[0]);
          block.store(to);
        } else {
          for (int j = 0; j < block_vecs; ++j) to[j] = x[0][j];
        }
      }
    }
  }

  /**
  Calls `cplx_finalize_loop()` with the right number of blocks per iteration.

  With `reorder` and `lines`, an iteration takes two blocks if vectors have 16 bytes and the number
  of blocks is even. Such vectors have four lanes, so the canonical order has four parts, and the
  loop writes them as four streams. Two neighbouring blocks have 4 vectors, or 64 bytes, for each
  stream. So a stream gets a whole cache line at a time, and not half of one.

  @tparam Cursor  the type of the cursor
  @param cursor   gives the elements of the output of the passes
  @param blocks   the number of blocks
  @param out      the spectrum
  @param e        the twiddles between the lanes (`Setup::e`)
  @param reorder  whether the spectrum is in the canonical order, else it is in the internal one
  @param lines    whether to write whole cache lines, if possible (`Setup::whole_lines()`)
  */
  template <class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_blocks(Cursor& cursor, int blocks, Vec* out,
                                                  const Vec* e, bool reorder, bool lines)
  {
    if (reorder && lines && sizeof(Vec) == 16 && blocks % 2 == 0)
      cplx_finalize_loop<2>(cursor, blocks, out, e, true);
    else cplx_finalize_loop<1>(cursor, blocks, out, e, reorder);
  }

  /**
  Does finalize for all blocks of a transform with eight lanes.

  The loop computes the addresses in the spectrum from the number of the block, and stores each
  block directly. With the results in an array as in `cplx_finalize_loop()`, Clang 22 for Windows
  keeps more vectors on the stack.

  How a block is loaded depends on the transform, so the caller gives a function for it. If the
  transform is not split, this function computes the address from the number of the block. A cursor
  would have the same effect on Clang for Windows as the array.

  @tparam Load    the type of `load`
  @param blocks   the number of blocks
  @param load     `load(block, k)` loads the elements of block k from the output of the passes, and
                  transposes the block
  @param out      the spectrum
  @param e        the twiddles between the lanes (`Setup::e`)
  @param reorder  whether the spectrum is in the canonical order, else it is in the internal one
  */
  template <class Load>
  static ALWAYS_INLINE(void) cplx_finalize_eight_lanes(int blocks, Load load, Vec* out,
                                                       const Vec* e, bool reorder)
  {
    static_assert(lanes == 8, "This loop is for eight lanes only.");
    for (int k = 0; k < blocks; ++k) {
      Block block;
      load(block, k);
      block.finalize(e + block_twiddles * k);
      if (reorder) block.store_ordered(out, k, blocks);
      else block.store(out + block_vecs * k);
    }
  }

  /// Makes the function `load` of `cplx_finalize_eight_lanes()` for a transform that is not split.
  /// @param in  the output of the passes
  /// @returns the function
  static ALWAYS_INLINE(auto) load_from(const Vec* in)
  {
    return [in](Block& block, int k)
               ALWAYS_INLINE_LAMBDA { block.load_transposed(in + block_vecs * k); };
  }

  /// Does finalize, with the spectrum in the internal order.
  /// @param Ncvec  the number of elements
  /// @param in     the output of the passes
  /// @param out    the spectrum
  /// @param e      the twiddles between the lanes (`Setup::e`)
  static ALWAYS_INLINE(void) cplx_finalize_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    assert(in != out);
    if constexpr (lanes == 8)
      cplx_finalize_eight_lanes(Ncvec / lanes, load_from(in), out, e, false);
    else {
      ArrayCursor cursor{in};
      cplx_finalize_blocks(cursor, Ncvec / lanes, out, e, false, false);
    }
  }

  /// Does finalize, with the spectrum in the internal order. The compiled form of
  /// `cplx_finalize_body()`.
  /// @param Ncvec  the number of elements
  /// @param in     the output of the passes
  /// @param out    the spectrum
  /// @param e      the twiddles between the lanes (`Setup::e`)
  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_finalize(int Ncvec, const Vec* in, Vec* out,
                                                         const Vec* e)
  {
    cplx_finalize_body(Ncvec, in, out, e);
  }

  /// Does finalize, with the spectrum in the canonical order.
  /// @param Ncvec  the number of elements
  /// @param in     the output of the passes
  /// @param out    the spectrum
  /// @param e      the twiddles between the lanes (`Setup::e`)
  /// @param lines  whether to write whole cache lines, see `cplx_finalize_blocks()`. Not used with
  ///               eight lanes: there, each pair of vectors already fills a cache line, or more.
  static ALWAYS_INLINE(void) cplx_finalize_reorder_body(int Ncvec, const Vec* in, Vec* out,
                                                        const Vec* e, [[maybe_unused]] bool lines)
  {
    assert(in != out);
    if constexpr (lanes == 8) cplx_finalize_eight_lanes(Ncvec / lanes, load_from(in), out, e, true);
    else {
      ArrayCursor cursor{in};
      cplx_finalize_blocks(cursor, Ncvec / lanes, out, e, true, lines);
    }
  }

  /// Does finalize, with the spectrum in the canonical order. The compiled form of
  /// `cplx_finalize_reorder_body()`.
  /// @param Ncvec  the number of elements
  /// @param in     the output of the passes
  /// @param out    the spectrum
  /// @param e      the twiddles between the lanes (`Setup::e`)
  /// @param lines  whether to write whole cache lines, see `cplx_finalize_blocks()`
  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_finalize_reorder(int Ncvec, const Vec* in, Vec* out,
                                                                 const Vec* e, bool lines)
  {
    cplx_finalize_reorder_body(Ncvec, in, out, e, lines);
  }

  /// Does preprocess for a spectrum in the internal order. This is the inverse of finalize, but the
  /// results are larger by the factor `lanes`.
  /// @param Ncvec  the number of elements
  /// @param in     the spectrum
  /// @param out    the input for the passes. Can be the same array as `in`, because the loop loads
  ///               a whole block before it stores the block.
  /// @param e      the twiddles between the lanes (`Setup::e`)
  static ALWAYS_INLINE(void) cplx_preprocess_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    // cplx_block.hpp says what the values of BlockStore are for
    constexpr BlockStore way    = Short ? BlockStore::whole : BlockStore::plain;
    const int            blocks = Ncvec / lanes;
    for (int k = 0; k < blocks; ++k) {
      Block block;
      block.load(in + block_vecs * k);
      block.preprocess(e + block_twiddles * k);
      block.template store_transposed<way>(out + block_vecs * k);
    }
  }

  /// Does preprocess for a spectrum in the internal order. The compiled form of
  /// `cplx_preprocess_body()`.
  /// @param Ncvec  the number of elements
  /// @param in     the spectrum
  /// @param out    the input for the passes. Can be the same array as `in`.
  /// @param e      the twiddles between the lanes (`Setup::e`)
  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                           const Vec* e)
  {
    cplx_preprocess_body(Ncvec, in, out, e);
  }

  /// Does preprocess for a spectrum in the canonical order. The results are those of
  /// `cplx_preprocess_body()`.
  /// @param Ncvec  the number of elements
  /// @param in     the spectrum
  /// @param out    the input for the passes
  /// @param e      the twiddles between the lanes (`Setup::e`)
  static ALWAYS_INLINE(void) cplx_reorder_preprocess_body(int Ncvec, const Vec* in, Vec* out,
                                                          const Vec* e)
  {
    // cplx_block.hpp says what the values of BlockStore are for
    constexpr BlockStore way    = Short ? BlockStore::whole : BlockStore::ordered;
    const int            blocks = Ncvec / lanes;
    assert(in != out);
    // Not const here, unlike in cplx_finalize_loop(): GCC 15 for 64-bit Arm would keep the pointers
    // in memory, and load them again for each block.
    auto ordered = Block::ordered_input(in, blocks);
    for (int k = 0; k < blocks; ++k) {
      Block block;
      if constexpr (lanes == 4) {
        // CplxBlock has no function for these loads with four lanes. If they were in a function,
        // even an inlined one, Apple's Clang would compute the addresses in another way, and the
        // loop would be slower on an M2 (docs/tuning.md).
        UNINTERLEAVE2_FROM(ordered.s0 + 2 * k, block.r0, block.i0);
        UNINTERLEAVE2_FROM(ordered.s1 + 2 * k, block.r1, block.i1);
        UNINTERLEAVE2_FROM(ordered.s2 + 2 * k, block.r2, block.i2);
        UNINTERLEAVE2_FROM(ordered.s3 + 2 * k, block.r3, block.i3);
      } else block.load_ordered(ordered, k, blocks);
      block.preprocess(e + block_twiddles * k);
      block.template store_transposed<way>(out + block_vecs * k);
    }
  }

  /// Does preprocess for a spectrum in the canonical order. The compiled form of
  /// `cplx_reorder_preprocess_body()`.
  /// @param Ncvec  the number of elements
  /// @param in     the spectrum
  /// @param out    the input for the passes
  /// @param e      the twiddles between the lanes (`Setup::e`)
  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_reorder_preprocess(int Ncvec, const Vec* in,
                                                                   Vec* out, const Vec* e)
  {
    cplx_reorder_preprocess_body(Ncvec, in, out, e);
  }

  /**
  Does the last step of a split transform.

  A split transform leaves its results in blocks, so element 1 does not follow element 0 in memory.
  One sweep reads the elements 0, 1, 2 and so on with a cursor, and does the next step at once:
  - in a forward transform, finalize, with or without the reordering;
  - in a backward transform, the change from vectors of real and of imaginary parts to interleaved
    complex numbers. These are the output of the transform.

  @tparam Cursor    the type of the cursor
  @param cursor     gives the elements 0, 1, 2 and so on
  @param Ncvec      the number of elements
  @param out        the output of the transform
  @param e          the twiddles between the lanes (`Setup::e`). Not used in a backward transform.
  @param direction  forward or backward
  @param reorder    whether the spectrum is in the canonical order. Not used in a backward
                    transform.
  @param lines      whether to write whole cache lines, see `cplx_finalize_blocks()`. Not used in a
                    backward transform.
  */
  template <class Cursor>
  static ALWAYS_INLINE(void) split_cplx_last_sweep(Cursor& cursor, int Ncvec, Vec* out,
                                                   const Vec* e, Direction direction, bool reorder,
                                                   [[maybe_unused]] bool lines)
  {
    // The backward direction comes first. In the other order, and also with == PFFFT_BACKWARD, GCC
    // 14 for 32-bit Arm keeps more values of the forward direction on the stack.
    if (direction != PFFFT_FORWARD) {
      for (int k = 0; k < Ncvec; ++k) {
        const Vec* element = cursor.get();
        INTERLEAVE2(element[0], element[1], out[2 * k], out[2 * k + 1]);
        cursor.advance();
      }
    } else if constexpr (lanes == 8) {
      const auto load = [&](Block& block, int)
                            ALWAYS_INLINE_LAMBDA { block.load_transposed_from(cursor); };
      cplx_finalize_eight_lanes(Ncvec / lanes, load, out, e, reorder);
    } else cplx_finalize_blocks(cursor, Ncvec / lanes, out, e, reorder, lines);
  }

  /// Does the last step of a split transform whose elements are in the blocks of the first level.
  /// If these blocks were split again, the elements inside each block follow each other already.
  /// `split_cplx_last_sweep()` explains the step.
  /// @param plan       the plan of the transform. The radix of its first pass is the number of
  ///                   blocks.
  /// @param src        the results of the blocks
  /// @param out        the output of the transform
  /// @param e          the twiddles between the lanes (`Setup::e`)
  /// @param direction  forward or backward
  /// @param reorder    whether the spectrum is in the canonical order (forward only)
  /// @param lines      whether to write whole cache lines (forward only)
  static NEVER_INLINE(void) split_cplx_last(const Plan& plan, const Vec* src, Vec* out,
                                            const Vec* e, Direction direction, bool reorder,
                                            bool lines)
  {
    assert(src != out);
    const int   p = plan.first()->ip, M = plan.first()->ido;
    BlockCursor cursor{src, p, M};
    split_cplx_last_sweep(cursor, p * M, out, e, direction, reorder, lines);
  }

  /// Does the last step of a composed split transform: one that has two levels or more, and one
  /// sweep for all of them. The elements are in the leaf blocks. `split_cplx_last_sweep()` explains
  /// the step.
  /// @param plan       the plan of the transform. Each of its first `plan.levels` passes is one
  ///                   level.
  /// @param src        the results of the leaf blocks
  /// @param out        the output of the transform
  /// @param e          the twiddles between the lanes (`Setup::e`)
  /// @param direction  forward or backward
  /// @param reorder    whether the spectrum is in the canonical order (forward only)
  /// @param lines      whether to write whole cache lines (forward only)
  static NEVER_INLINE(void) split_cplx_last_composed(const Plan& plan, const Vec* src, Vec* out,
                                                     const Vec* e, Direction direction,
                                                     bool reorder, bool lines)
  {
    assert(src != out);
    SplitPos pos;
    pos.init(plan.first(), plan.levels);
    LeafCursor cursor{src, pos};
    split_cplx_last_sweep(cursor, plan.length(), out, e, direction, reorder, lines);
  }

  /// Copies a spectrum and changes its order.
  /// @param blocks     the number of blocks
  /// @param in         the spectrum
  /// @param out        the spectrum in the other order. Must be another array:
  ///                   `Reorder::zreorder()`, the only caller, checks this.
  /// @param direction  forward: from the internal to the canonical order; backward: the other way
  static ALWAYS_INLINE(void) zreorder(ptrdiff_t blocks, const Vec* in, Vec* out,
                                      Direction direction)
  {
    // Moves one pair of vectors of block k: r_q and i_q, where q is the index that cplx_block.hpp
    // calls s. These are the v numbers F(v*(k + q*blocks)) onwards. In units of v complex numbers,
    // which are two vectors, they are at the place v*k + q in the internal order, and at k +
    // q*blocks in the canonical one.
    //
    // The results go through a and b, so that the compiler stores them in the order of the
    // addresses. If the macros wrote directly to out, the compiler could store them in the other
    // order, which is slower (docs/tuning.md).
    auto move_element = [&](ptrdiff_t k, int q) ALWAYS_INLINE_LAMBDA {
      const ptrdiff_t i = lanes * k + q, c = k + q * blocks;  // internal, canonical
      Reg             a, b;
      if constexpr (L::interleaved_access) {  // one instruction moves both vectors
        if (direction == PFFFT_FORWARD)
          Ops::store_interleaved(out + 2 * c, in[2 * i], in[2 * i + 1]);
        else Ops::load_interleaved(in + 2 * c, out[2 * i], out[2 * i + 1]);
      } else if (direction == PFFFT_FORWARD) {
        INTERLEAVE2(in[2 * i], in[2 * i + 1], a, b);
        out[2 * c]     = a;
        out[2 * c + 1] = b;
      } else {
        UNINTERLEAVE2(in[2 * c], in[2 * c + 1], a, b);
        out[2 * i]     = a;
        out[2 * i + 1] = b;
      }
    };
    if constexpr (L::interleaved_access) {
      // Only RISC-V with eight lanes has interleaved_access, so v = 8 here. The loop at the end of
      // the function takes one block after the other. In the backward direction, that loop reads
      // eight streams at the same time, one for each part of the canonical order. For arrays of
      // more than 32 KiB, reading one stream after the other is faster. The limit is a constant and
      // not a threshold of the tuning, because only one of these CPUs was measured
      // (docs/tuning.md).
      if (direction == PFFFT_BACKWARD && L::block_vecs * blocks * sizeof(Vec) > 32768) {
        for (int q = 0; q < lanes; ++q)
          for (ptrdiff_t k = 0; k < blocks; ++k) move_element(k, q);
        return;
      }
    }
    for (ptrdiff_t k = 0; k < blocks; ++k) {
#pragma GCC unroll reorder_unroll
      for (int q = 0; q < lanes; ++q) move_element(k, q);
    }
  }
};

}  // namespace

#endif  // PFFFT_FFT_STEPS_STEPS_COMPLEX_HPP
