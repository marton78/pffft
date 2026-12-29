// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The first pass of a complex transform, fused with the sweep over the array before it:
// SplitTop.
//
// Contract: The result has the same bits as that of the sweep and the pass one after the
// other. The input and the output can be the same array, except in the mode reorder_preprocess.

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

// The first pass of a split complex transform (Transform::split_cplx) fused
// with the sweep before it (SplitTopMode). That saves a sweep over the array.
// The butterflies are those of the passes CplxPass<L, P> with l1 == 1, for
// the same results bit for bit (their functions bfly). SplitTop has loops of
// its own: if the loops of these passes could do the sweep too, complex
// transforms in the cache would be slower (docs/tuning.md).
//
// The p inputs of element m of the pass are elements m + j*M (block j) of
// what the sweep writes. The preprocess makes 4 elements, 4G to 4G+3, from
// the 8 vectors of its group G, so the backward pass needs M % 4 == 0
// (fused()). It preprocesses chunk_bytes of each block
// into tmp, the scratch array of the blocks' DFTs, then runs the pass over
// them. To read the 4p streams of the reorder (4 per block) group by group,
// or in small chunks, takes more time than the sweep that this saves.
//
// With l1 == 1, the p outputs of an element have the places of its p inputs.
// body() reads all inputs of a step before it writes, so the pass works in
// place. The other passes do not. The preprocess keeps the elements of a group
// in place too, but the reorder does not.
//
// A template of the layout L, as the passes. body is the loop. It takes the radix
// p, the mode and the flags as arguments, and split_top passes constants
// for them. With template parameters instead, GCC makes the whole-line loop
// of split_top<4, uninterleave> for SSE2 with more stack accesses.
// split_top<P, Mode>, out of line, is the kernel for one radix and
// mode, and inlines body once for each set of flags that the radix has;
// call() and call_mode() pick the kernel for p. The forward mode is built for
// four and for eight lanes (cfftf_interleaved_ps uses it), and so is the mode without a
// sweep (first_backward_pass_in_place). The backward modes with a sweep, those
// of the split transforms, are for four only. A further radix goes into has_radix()
// (and max_radix), its butterfly into bfly(), and its kernels into
// call_mode().
namespace {
// The sweep before the first pass, which SplitTop fuses with it. The benchmark scripts name the
// kernels with the numbers of the modes, as split_top<3, 0>.
enum class SplitTopMode {
  uninterleave       = 0,  // forward: the interleaved input
  preprocess         = 1,  // backward: cplx_preprocess
  reorder_preprocess = 2,  // backward, ordered: cplx_reorder_preprocess
  none               = 3   // backward: no sweep, only the pass
};

template <class L> struct SplitTop
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  // the radices that have kernels
  static constexpr bool has_radix(int p) { return p == 3 || p == 4 || p == 5; }

  // the largest of them: x in body() and the chunks that
  // split_top_stack_ps() has on the stack are made for it
  static constexpr int max_radix = 5;

  // whether a kernel can do the first pass of a transform of p*M elements, of radix p, together
  // with the step before it
  static constexpr bool fused(int p, int M) { return has_radix(p) && M % 4 == 0; }

  // the backward modes preprocess this many bytes of each block at a time
  static constexpr size_t chunk_bytes = 131072;
  // in place they have an array of this size on the stack, for the chunks of
  // all blocks together
  static constexpr size_t stack_bytes = 16384;
  // whether the layout has the backward modes with a sweep
  static constexpr bool has_backward_modes = L::lanes == 4;

  // x[0..7]: elements 4G to 4G+3 (real and imaginary vectors) of the output of
  // cplx_preprocess or cplx_reorder_preprocess (mode) of in. A group is a block of
  // these steps. groups is the number of groups in the array.
  static ALWAYS_INLINE(void) pre_group(SplitTopMode mode, const Vec* in, size_t G, size_t groups,
                                       const Vec* e, Vec* x)
  {
    CplxBlock<L> block;
    if (mode == SplitTopMode::preprocess) {
      block.load(in + L::block_vecs * G);
    } else {
      // Not through the four pointers of ordered_input: with them, the loops get longer.
      const Vec* g = in + 2 * G;
      UNINTERLEAVE2(g[0], g[1], block.r0, block.i0);
      UNINTERLEAVE2(g[2 * groups], g[2 * groups + 1], block.r1, block.i1);
      UNINTERLEAVE2(g[4 * groups], g[4 * groups + 1], block.r2, block.i2);
      UNINTERLEAVE2(g[6 * groups], g[6 * groups + 1], block.r3, block.i3);
    }
    block.preprocess(e + L::block_twiddles * G);
    block.template store_transposed<BlockStore::plain>(x);
  }

  // the butterflies of the passes of radix 3, 4 and 5 for element i/2: input j is x[2j],
  // x[2j+1], output j goes to ch[i + j*ido]
  template <Direction D>
  static ALWAYS_INLINE(void) bfly3(const Vec* x, Vec* ch, int i, int ido, const Scalar* wa1,
                                   const Scalar* wa2, const int flags)
  {
    if (flags & PASS_PREFETCH) prefetch_rows<L, 3>(ch + i, ido);
    CplxPass<L, 3>::template bfly<D>(x, 2, wa1 + i, wa2 + i, ch + i, ido);
  }

  // the radix-4 butterfly for the element at i. With PASS_WHOLE_LINES also the one for the next
  // element, whose inputs are x[8] to x[15]: each output stream then gets the two elements, a whole
  // 64-byte line, at a time.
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

  template <Direction D>
  static ALWAYS_INLINE(void) bfly5(const Vec* x, Vec* ch, int i, int ido, const Scalar* wa1,
                                   const Scalar* wa2, const Scalar* wa3, const Scalar* wa4)
  {
    constexpr int sign = sign_of(D);
    using Pass         = CplxPass<L, 5>;
    Pass::template bfly<D>(x, 2, wa1 + i, wa2 + i, wa3 + i, wa4 + i, Pass::sin1 * sign,
                           Pass::sin2 * sign, ch + i, ido);
  }

  // the butterfly of radix p for the element at i, or for two elements (bfly4)
  template <Direction D>
  static ALWAYS_INLINE(void) bfly(const int p, const Vec* x, Vec* ch, int i, int ido,
                                  const Scalar* wa, const int flags)
  {
    if (p == 3) bfly3<D>(x, ch, i, ido, wa, wa + ido, flags);
    else if (p == 4) bfly4<D>(x, ch, i, ido, wa, flags);
    else bfly5<D>(x, ch, i, ido, wa, wa + ido, wa + 2 * ido, wa + 3 * ido);
  }

  // the radix-p pass with l1 == 1 over the p blocks of M elements of what the
  // sweep of mode would write from in, into ch; wa as for the kernels
  // of the passes CplxPass<L, P>
  template <Direction D>
  static ALWAYS_INLINE(void) body(const int p, const SplitTopMode mode, int M, const Vec* in,
                                  Vec* ch, const Scalar* wa, [[maybe_unused]] const Vec* e,
                                  [[maybe_unused]] Vec* tmp, [[maybe_unused]] size_t chunk,
                                  const int flags)
  {
    const int ido = 2 * M;
    // elements per step: 2 with PASS_WHOLE_LINES (only in radix 4), so that each output stream gets
    // a whole 64-byte line at a time (ido = 2M, a multiple of 8: fused())
    const int ne = flags & PASS_WHOLE_LINES ? 2 : 1;
    Reg       x[2 * max_radix * 2];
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
      // the preprocess of chunk bytes of each block into tmp, then the pass over them
      size_t groups = size_t(p) * M / 4, Mg = M / 4, gn;
      size_t C = chunk / (8 * sizeof(Vec));  // groups; tmp holds p*8*C vectors
      if (C > Mg) C = Mg;
      if (C < 1) C = 1;
      for (size_t g0 = 0; g0 < Mg; g0 += gn) {
        gn = Mg - g0 < C ? Mg - g0 : C;
        for (int j = 0; j < p; ++j) {
          for (size_t g = 0; g < gn; ++g) {
            pre_group(mode, in, j * Mg + g0 + g, groups, e, tmp + 8 * (j * C + g));
          }
        }
        for (int i = 0; i < int(8 * gn); i += 2 * ne) {
          for (int s = 0; s < ne; ++s) {
            for (int j = 0; j < p; ++j) {
              const size_t from = 8 * j * C + i + 2 * s;
              const int    to   = 2 * (p * s + j);
              x[to]             = tmp[from];
              x[to + 1]         = tmp[from + 1];
            }
          }
          bfly<D>(p, x, ch, int(8 * g0) + i, ido, wa, flags);
        }
      }
    }
  }

  // The pass for radix P and mode Mode with the kernel for flags. Only P == 4 can store whole
  // lines, and P == 5 does not prefetch.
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

  // the kernel for radix p in the mode Mode
  template <SplitTopMode Mode>
  static ALWAYS_INLINE(void) call_mode(int p, int M, const Vec* in, Vec* ch, const Scalar* wa,
                                       const Vec* e, Vec* tmp, size_t chunk, int flags)
  {
    if (p == 3) split_top<3, Mode>(M, in, ch, wa, e, tmp, chunk, flags);
    else if (p == 4) split_top<4, Mode>(M, in, ch, wa, e, tmp, chunk, flags);
    else split_top<5, Mode>(M, in, ch, wa, e, tmp, chunk, flags);
  }

  // The first pass of a backward transform, in place. The passes CplxPass<L, P> cannot do this:
  // the compiler may assume that their two arrays do not overlap. The results have the same bits.
  // The radix must have a kernel here. It has one if the transform has two passes or more, except
  // with one lane.
  static ALWAYS_INLINE(void) first_backward_pass_in_place(int p, int M, Vec* x, const Scalar* wa,
                                                          int flags)
  {
    assert(has_radix(p) && M % 2 == 0);
    call_mode<SplitTopMode::none>(p, M, x, x, wa, nullptr, nullptr, 0, flags);
  }

  // the kernel for radix p and mode, any of those with a sweep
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
