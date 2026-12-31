// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `SplitTop`: the first pass of a complex transform, fused with the step before it.

**What is fused.** Before the first pass, a complex transform has a step that reads and writes the
whole array:

    forward               uninterleave: separates the real and the imaginary parts of the input
    backward              preprocess: distributes the spectrum over the lanes
    backward, ordered     reorder, then preprocess

`SplitTop` does this step and the pass in one sweep over the array. That saves a sweep, which counts
if the array is larger than the cache. The result has the same bits as the step and the pass one
after the other, because the butterflies are the same functions: `bfly()` of `CplxPass<L, 3>`,
`CplxPass<L, 4>` and `CplxPass<L, 5>`. docs/glossary.md explains the terms.

**Who calls it.** All split complex transforms (`Split::split_top_ps()`), and the forward ones of
length 48 or more that are not split (`Passes::cfftf_interleaved_ps()`), if `fused()` is true. The
functions for the shortest transforms use `body()` directly (`short_transform.hpp`). Backward
transforms that are not split do not use this fusion.

`SplitTop` can also run the first pass alone, in place. Some backward transforms need this
(`first_backward_pass_in_place()`).

**How it works.** The first pass has radix p, and `l1` is 1. So its input is a single block of p
rows, and each row has M elements, where M is n/p. Butterfly m of the pass combines the elements m
of all p rows. In a split transform, the p rows of the output are the p blocks that are transformed
next (`split.hpp`).

- Forward, the loop loads the p interleaved elements of a butterfly, uninterleaves them in
  registers, and computes the butterfly.
- Backward, preprocess makes v elements at a time from a block of the step (2v vectors, see
  `steps/cplx_block.hpp`), where v is the number of lanes: block k makes the elements v*k to
  v*k + v - 1. So M must be a multiple of v. This is so in every split transform
  (`Split::split_levels()`).

  The loop does not preprocess one block of each row in turn, because this has too many streams. An
  ordered spectrum has v streams for each of the p rows, and reading v*p streams in turn takes more
  time than the fusion saves. Small chunks do not help either. So the loop divides the rows into
  large chunks (`chunk_bytes`). It preprocesses the first chunk of row 0, then the first chunk of
  row 1 and so on, into an array for intermediate results. Then it runs the pass over these p
  chunks, and goes on with the second chunk of each row.

**In place.** With `l1` = 1, the p outputs of a butterfly have the same places as its p inputs. The
loop reads all inputs of an iteration before it writes, so the input and the output can be the same
array. Preprocess also writes the elements of a block to the place that it has read. Only the
reorder reads from other places. So the ordered backward transform needs different arrays.

**Why the loops are here,** and not in `CplxPass`: if the loops of the passes could also do the step
before the pass, complex transforms that fit in the cache would be slower (docs/tuning.md, "Choices
that are the same on all CPUs").

**The functions.** `call()` and `call_mode()` choose the function for a radix and a mode. This is
`split_top<P, Mode>()`, a function that is not inlined. It chooses the flags, and contains the code
of `body()`, the loop, once for each set of flags. `body()` gets the radix, the mode and the flags
as ordinary arguments, which are constants when it is inlined. As template arguments, they make GCC
compile one loop (radix 4 with whole lines, for double with SSE2) with more accesses to the stack.

To add a radix, change `has_radix()`, `max_radix`, `bfly()` and `call_mode()`.
*/

#ifndef PFFFT_FFT_SPLIT_TOP_HPP
#define PFFFT_FFT_SPLIT_TOP_HPP

#include "../pffft_config.h"
#include "../simd/pf_backend.h"
#include "direction.hpp"
#include "layout.hpp"
#include "passes/pass_policy.hpp"
#include "passes/radix.hpp"
#include "passes/radix_complex_2_to_5.hpp"
#include "steps/cplx_block.hpp"
#include "steps/cplx_block4.hpp"

#include <cassert>
#include <cstddef>

namespace {
/// The step that `SplitTop` does before the first pass. The benchmark scripts name the compiled
/// functions by the numbers, for example `split_top<3, 0>`.
enum class SplitTopMode {
  uninterleave       = 0,  // forward: the interleaved input
  preprocess         = 1,  // backward: cplx_preprocess
  reorder_preprocess = 2,  // backward, ordered: cplx_reorder_preprocess
  none               = 3   // backward: no sweep, only the pass
};

/// The first pass of a complex transform with the step before it. The comment at the top of this
/// file explains how it works.
/// @tparam L  the layout. If it cannot split transforms (`L::has_split`), there are only the modes
///            `uninterleave` and `none`.
template <class L> struct SplitTop
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// Says whether there are kernels for a radix.
  /// @param p  the radix
  /// @returns true for 3, 4 and 5
  static constexpr bool has_radix(int p) { return p == 3 || p == 4 || p == 5; }

  /// The largest of these radices. It decides how large the array `x` in `body()` is, and the array
  /// of `Split::split_top_stack_ps()` on the stack.
  static constexpr int max_radix = 5;

  /// Says whether the first pass of a transform can be fused with the step before it.
  /// @param p  the radix of the pass
  /// @param M  the number of elements in a row of the pass
  /// @returns true if there is a kernel
  static constexpr bool fused(int p, int M) { return has_radix(p) && M % 4 == 0; }

  /// The size in bytes of the chunk of each row that a backward transform preprocesses at a time
  /// (docs/tuning.md, "Choices that are the same on all CPUs").
  static constexpr size_t chunk_bytes = 131072;

  /// The size in bytes of the array on the stack that a backward transform in place has for the
  /// chunks of all rows together.
  static constexpr size_t stack_bytes = 16384;

  /// Whether the layout has the modes `preprocess` and `reorder_preprocess`. Only split transforms
  /// use them.
  static constexpr bool has_backward_modes = L::has_split;

  /// Computes one block of the output of preprocess: as many elements as the layout has lanes.
  /// @param mode    `preprocess` or `reorder_preprocess`
  /// @param in      the spectrum, in the internal or in the canonical order
  /// @param k       the number of the block. The first result is the element k * `L::lanes`.
  /// @param blocks  the number of blocks in the whole array
  /// @param e       the twiddles between the lanes
  /// @param x       gets the elements: `L::block_vecs` vectors, the real and the imaginary parts in
  ///                turn
  static ALWAYS_INLINE(void) preprocess_block(SplitTopMode mode, const Vec* in, size_t k,
                                              size_t blocks, const Vec* e, Vec* x)
  {
    CplxBlock<L> block;
    if (mode == SplitTopMode::preprocess) {
      block.load(in + L::block_vecs * k);
    } else if constexpr (L::lanes == 8) {
      block.load_ordered(CplxBlock<L>::ordered_input(in, int(blocks)), int(k), int(blocks));
    } else {
      // Not with the four pointers of CplxBlock::ordered_input(): the loops would get longer.
      const Vec* from = in + 2 * k;
      UNINTERLEAVE2(from[0], from[1], block.r0, block.i0);
      UNINTERLEAVE2(from[2 * blocks], from[2 * blocks + 1], block.r1, block.i1);
      UNINTERLEAVE2(from[4 * blocks], from[4 * blocks + 1], block.r2, block.i2);
      UNINTERLEAVE2(from[6 * blocks], from[6 * blocks + 1], block.r3, block.i3);
    }
    block.preprocess(e + L::block_twiddles * k);
    block.template store_transposed<BlockStore::plain>(x);
  }

  /// Computes one butterfly of radix 3 and stores its outputs.
  /// @tparam D          forward or backward
  /// @param x          the inputs: input j is x[2j] (real parts) and x[2j+1] (imaginary parts)
  /// @param ch         the output of the pass
  /// @param i          where the element is in its row, counted in vectors
  /// @param ido        the number of vectors in a row. Output j goes to `ch[i + j*ido]`.
  /// @param wa1, wa2   the twiddles for the legs 1 and 2
  /// @param flags      the flags of the pass
  template <Direction D>
  static ALWAYS_INLINE(void) bfly3(const Vec* x, Vec* ch, int i, int ido, const Scalar* wa1,
                                   const Scalar* wa2, const int flags)
  {
    if (flags & PASS_PREFETCH) prefetch_rows<L, 3>(ch + i, ido);
    CplxPass<L, 3>::template bfly<D>(x, 2, wa1 + i, wa2 + i, ch + i, ido);
  }

  /**
  Computes one butterfly of radix 4 and stores its outputs, or two butterflies with
  `PASS_WHOLE_LINES`.

  With this flag, the function also computes the butterfly for the next element, whose inputs are
  `x[8]` to `x[15]`. Then it writes four vectors to each row at once, a whole line of 64 bytes.

  @tparam D          forward or backward
  @param x          the inputs: input j is x[2j] and x[2j+1]
  @param ch         the output of the pass
  @param i          where the first element is in its row, counted in vectors
  @param ido        the number of vectors in a row. Output j goes to `ch[i + j*ido]`.
  @param wa         the twiddles of the pass
  @param flags      the flags of the pass
  */
  template <Direction D>
  static ALWAYS_INLINE(void) bfly4(const Vec* x, Vec* ch, int i, int ido, const Scalar* wa,
                                   const int flags)
  {
    Vec* y = ch + i;
    if (flags & PASS_PREFETCH) prefetch_rows<L, 4>(y, ido);
    if (!(flags & PASS_WHOLE_LINES)) {
      CplxPass<L, 4>::template bfly<D>(x, 2, wa + i, wa + ido + i, wa + 2 * ido + i, y, ido);
      return;
    }
    Reg o[8], q[8];
    CplxPass<L, 4>::template bfly<D>(x, 2, wa + i, wa + ido + i, wa + 2 * ido + i, o, 2);
    CplxPass<L, 4>::template bfly<D>(x + 8, 2, wa + i + 2, wa + ido + i + 2, wa + 2 * ido + i + 2,
                                     q, 2);
    for (int j = 0; j < 4; ++j) {
      y[j * ido]     = o[2 * j];
      y[j * ido + 1] = o[2 * j + 1];
      y[j * ido + 2] = q[2 * j];
      y[j * ido + 3] = q[2 * j + 1];
    }
  }

  /// Computes one butterfly of radix 5 and stores its outputs.
  /// @tparam D          forward or backward
  /// @param x          the inputs: input j is x[2j] and x[2j+1]
  /// @param ch         the output of the pass
  /// @param i          where the element is in its row, counted in vectors
  /// @param ido        the number of vectors in a row. Output j goes to `ch[i + j*ido]`.
  /// @param wa1, wa2, wa3, wa4  the twiddles for the legs 1 to 4
  template <Direction D>
  static ALWAYS_INLINE(void) bfly5(const Vec* x, Vec* ch, int i, int ido, const Scalar* wa1,
                                   const Scalar* wa2, const Scalar* wa3, const Scalar* wa4)
  {
    constexpr int sign = sign_of(D);
    using Pass         = CplxPass<L, 5>;
    Pass::template bfly<D>(x, 2, wa1 + i, wa2 + i, wa3 + i, wa4 + i, Pass::sin1 * sign,
                           Pass::sin2 * sign, ch + i, ido);
  }

  /// Computes the butterfly of radix `p` for one element, or for two elements with radix 4 and
  /// `PASS_WHOLE_LINES`, and stores the outputs.
  /// @tparam D          forward or backward
  /// @param p          the radix, 3, 4 or 5
  /// @param x          the inputs: input j is x[2j] and x[2j+1]
  /// @param ch         the output of the pass
  /// @param i          where the first element is in its row, counted in vectors
  /// @param ido        the number of vectors in a row
  /// @param wa         the twiddles of the pass
  /// @param flags      the flags of the pass
  template <Direction D>
  static ALWAYS_INLINE(void) bfly(const int p, const Vec* x, Vec* ch, int i, int ido,
                                  const Scalar* wa, const int flags)
  {
    if (p == 3) bfly3<D>(x, ch, i, ido, wa, wa + ido, flags);
    else if (p == 4) bfly4<D>(x, ch, i, ido, wa, flags);
    else bfly5<D>(x, ch, i, ido, wa, wa + ido, wa + 2 * ido, wa + 3 * ido);
  }

  /**
  The loop: the step before the pass, and the pass of radix `p` with `l1` = 1.

  @tparam D          the direction. It must suit `mode`.
  @param p          the radix, 3, 4 or 5
  @param mode       the step before the pass
  @param M          the number of elements in a row
  @param in         the input of the step
  @param ch         the output of the pass
  @param wa         the twiddles of the pass
  @param e          the twiddles between the lanes. Used only if `mode` contains preprocess.
  @param tmp        the array for the results of preprocess, with room for `p * chunk` bytes. Used
                    only if `mode` contains preprocess.
  @param chunk      the number of bytes of each row that are preprocessed at a time. Used only if
                    `mode` contains preprocess.
  @param flags      the flags of the pass
  */
  template <Direction D>
  static ALWAYS_INLINE(void) body(const int p, const SplitTopMode mode, int M, const Vec* in,
                                  Vec* ch, const Scalar* wa, [[maybe_unused]] const Vec* e,
                                  [[maybe_unused]] Vec* tmp, [[maybe_unused]] size_t chunk,
                                  const int flags)
  {
    const int ido = 2 * M;
    // The elements per iteration. With PASS_WHOLE_LINES (only in radix 4) these are two, so that
    // each output row gets a whole line at a time. This works because ido = 2*M is a multiple of 4.
    const int ne = flags & PASS_WHOLE_LINES ? 2 : 1;
    // The inputs of the butterflies: input j of element s is at 2*(p*s + j).
    Reg x[2 * max_radix * 2];
    if (mode == SplitTopMode::uninterleave || mode == SplitTopMode::none) {
      for (int i = 0; i < ido; i += 2 * ne) {
        for (int s = 0; s < ne; ++s) {
          for (int j = 0; j < p; ++j) {
            const int from = i + 2 * s + j * ido, to = 2 * (p * s + j);
            if (mode == SplitTopMode::uninterleave) {
              UNINTERLEAVE2_AT(in, from, x[to], x[to + 1]);
            } else {
              x[to]     = in[from];
              x[to + 1] = in[from + 1];
            }
          }
        }
        bfly<D>(p, x, ch, i, ido, wa, flags);
      }
    } else if constexpr (has_backward_modes) {
      // The numbers of blocks of the step: in the whole array, in a row, in the current chunk, and
      // in a full chunk (C). The chunk of row j is in tmp from vector block_vecs*j*C on.
      assert(M % L::lanes == 0);
      constexpr int block_vecs = L::block_vecs;
      size_t        blocks = size_t(p) * M / L::lanes, row_blocks = M / L::lanes, chunk_blocks;
      size_t        C = chunk / (block_vecs * sizeof(Vec));
      if (C > row_blocks) C = row_blocks;
      if (C < 1) C = 1;
      // k0 is the first block of the chunk in its row, k a block in the chunk
      for (size_t k0 = 0; k0 < row_blocks; k0 += chunk_blocks) {
        chunk_blocks = row_blocks - k0 < C ? row_blocks - k0 : C;
        for (int j = 0; j < p; ++j) {
          for (size_t k = 0; k < chunk_blocks; ++k) {
            preprocess_block(mode, in, j * row_blocks + k0 + k, blocks, e,
                             tmp + block_vecs * (j * C + k));
          }
        }
        for (int i = 0; i < int(block_vecs * chunk_blocks); i += 2 * ne) {
          for (int s = 0; s < ne; ++s) {
            for (int j = 0; j < p; ++j) {
              const size_t from = block_vecs * j * C + i + 2 * s;
              const int    to   = 2 * (p * s + j);
              x[to]             = tmp[from];
              x[to + 1]         = tmp[from + 1];
            }
          }
          bfly<D>(p, x, ch, int(block_vecs * k0) + i, ido, wa, flags);
        }
      }
    }
  }

  /**
  The compiled function for one radix and one mode. It chooses the loop for the flags of the pass.
  Only radix 4 has loops that store whole lines, and radix 5 has none that prefetch.

  @tparam P     the radix
  @tparam Mode  the step before the pass
  @param M      the number of elements in a row
  @param in     the input of the step
  @param ch     the output of the pass
  @param wa     the twiddles of the pass
  @param e      the twiddles between the lanes
  @param tmp    the array for the results of preprocess
  @param chunk  the number of bytes of each row that are preprocessed at a time
  @param flags  the flags of the pass

  `body()` describes when `e`, `tmp` and `chunk` are used.
  */
  template <int P, SplitTopMode Mode>
  static NEVER_INLINE(void) split_top(int M, const Vec* in, Vec* ch, const Scalar* wa, const Vec* e,
                                      Vec* tmp, size_t chunk, int flags)
  {
    static_assert(has_radix(P) && (Mode == SplitTopMode::uninterleave ||
                                   Mode == SplitTopMode::none || has_backward_modes),
                  "no such split top");
    static_assert(P <= max_radix, "arrays too small for this radix");
    constexpr Direction D = Mode == SplitTopMode::uninterleave ? PFFFT_FORWARD : PFFFT_BACKWARD;
    constexpr int choice  = (P == 4 ? CplxPass<L, 4>::lines : 0) | (P == 5 ? 0 : PASS_PREFETCH);
    with_flags<L, 0, choice>(flags, [&](auto F) ALWAYS_INLINE_LAMBDA {
      body<D>(P, Mode, M, in, ch, wa, e, tmp, chunk, F);
    });
  }

  /// Calls the function for a radix.
  /// @tparam Mode  the step before the pass
  /// @param p      the radix, 3, 4 or 5
  /// @param M      the number of elements in a row
  /// @param in     the input of the step
  /// @param ch     the output of the pass
  /// @param wa     the twiddles of the pass
  /// @param e, tmp, chunk  as in `body()`
  /// @param flags  the flags of the pass
  template <SplitTopMode Mode>
  static ALWAYS_INLINE(void) call_mode(int p, int M, const Vec* in, Vec* ch, const Scalar* wa,
                                       const Vec* e, Vec* tmp, size_t chunk, int flags)
  {
    if (p == 3) split_top<3, Mode>(M, in, ch, wa, e, tmp, chunk, flags);
    else if (p == 4) split_top<4, Mode>(M, in, ch, wa, e, tmp, chunk, flags);
    else split_top<5, Mode>(M, in, ch, wa, e, tmp, chunk, flags);
  }

  /**
  Runs the first pass of a backward transform in place, without a step before it.

  The passes of `CplxPass` cannot work in place, because the compiler may assume that their input
  and output do not overlap. The results have the same bits.

  The radix must be 3, 4 or 5. This is always so if the layout has more than one lane and the
  transform has at least two passes.

  @param p      the radix
  @param M      the number of elements in a row, an even number
  @param x      the input and the output
  @param wa     the twiddles of the pass
  @param flags  the flags of the pass
  */
  static ALWAYS_INLINE(void) first_backward_pass_in_place(int p, int M, Vec* x, const Scalar* wa,
                                                          int flags)
  {
    assert(has_radix(p) && M % 2 == 0);
    call_mode<SplitTopMode::none>(p, M, x, x, wa, nullptr, nullptr, 0, flags);
  }

  /// Calls the function for a radix and a mode.
  /// @param p      the radix, 3, 4 or 5
  /// @param mode   the step before the pass, not `none`
  /// @param M      the number of elements in a row
  /// @param in     the input of the step
  /// @param ch     the output of the pass
  /// @param wa     the twiddles of the pass
  /// @param e, tmp, chunk  as in `body()`
  /// @param flags  the flags of the pass
  static ALWAYS_INLINE(void) call(int p, SplitTopMode mode, int M, const Vec* in, Vec* ch,
                                  const Scalar* wa, const Vec* e, Vec* tmp, size_t chunk, int flags)
  {
    if (mode == SplitTopMode::uninterleave)
      call_mode<SplitTopMode::uninterleave>(p, M, in, ch, wa, e, tmp, chunk, flags);
    else if (mode == SplitTopMode::preprocess)
      call_mode<SplitTopMode::preprocess>(p, M, in, ch, wa, e, tmp, chunk, flags);
    else call_mode<SplitTopMode::reorder_preprocess>(p, M, in, ch, wa, e, tmp, chunk, flags);
  }
};
}  // namespace

#endif  // PFFFT_FFT_SPLIT_TOP_HPP
