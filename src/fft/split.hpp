// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// Long transforms, which are split into blocks that fit in the cache: the drivers and the sweeps
// (Split), and the calls of SplitTop for the first pass of a complex one. Also the position in a
// composed transform (SplitPos, LeafGroups).
//
// Contract: The result has the same bits as that of the transform that is not split. Only
// layouts with four lanes split. SplitTop::fused says whether SplitTop can do the first pass.
// The backward first pass needs a scratch array: split_top_ps gets it from the caller,
// split_top_stack_ps has it on the stack.

#ifndef PFFFT_FFT_SPLIT_HPP
#define PFFFT_FFT_SPLIT_HPP

#include "../pffft_config.h"
#include "direction.hpp"
#include "factors.hpp"
#include "layout.hpp"
#include "passes/passes.hpp"
#include "passes/radix.hpp"
#include "passes/radix_real_4.hpp"
#include "passes/radix_real_5_8_6.hpp"
#include "split_top.hpp"

#include <cassert>
#include <cstddef>

// Why long transforms are split, and how.
//
// In a transform that is not split, each pass reads one whole array and writes
// another one. If the two arrays do not fit in the cache, every pass goes
// through memory. The split transforms go through memory only three or four
// times. They still access it in streams. The four-step algorithm needs strided
// access, which is much slower (docs/tuning.md).
//
// The pass with l1 == 1, of radix p, splits a DFT of length n into p DFTs of
// length n/p, each on a contiguous block. In a complex transform, and in
// the real backward one, it is the first pass (decimation in frequency):
//
//   block j [i] = w_n^(i*j) sum_a w_p^(a*j) x[i + a*n/p],   DFT(block j)[m] = X[j + p*m]
//
// so a sweep interleaves the blocks after their DFTs. In the real forward
// transform, it is the last pass (decimation in time). There a sweep comes
// first that deinterleaves: it puts x[j + p*m] into block j.
//
// The blocks are transformed one after the other, each while it is in the
// cache. A block is split again while it takes more bytes than the split
// threshold of the setup. The DFT of a block has the remaining factors. It uses
// the twiddles of the whole transform, because those of a pass depend only on
// ip*ido. So the result has the same bits as without the split.
//
// In the complex transforms, two sweeps do two steps at once. split_top_ps does
// the first pass and the step before it, split_cplx_last the interleave and the
// step after it.
//
// Arrays of at most split_max_real or split_max_complex bytes
// (pffft_tuning_t) are not split. The best size differs a lot between CPUs
// (docs/tuning.md).

namespace {

// The position of element K in the leaf blocks of a composed split transform with L levels. The
// index is K = j_1 + p_1*(j_2 + p_2*(... + p_L*m)): the element is in block j_l at level l, and it
// is element m of its leaf block. The position `off` is j_1*M_1 + ... + j_L*M_L + m, where M_l is
// the length of the blocks of level l. It counts elements: 2 vectors in a complex transform, 1 in a
// real one. next() steps from K to K + 1.
struct SplitPos
{
  // p and M are the radix and the ido of the pass of the level. They are copies: with a pointer to
  // the plan, Clang reloads the pointer from the stack several times per block on x86. They stand
  // next to j: with an array for each of the three, GCC vectorizes the short loop of init().
  struct Level
  {
    int    p, j;
    size_t M;
  };

  Level  level[Factors::max_count];
  int    levels;
  size_t off;

  // goes to element 0; passes: one per level
  void init(const Pass* passes, int count)
  {
    levels = count;
    off    = 0;
    for (int l = 0; l < levels; ++l) level[l] = {passes[l].ip, 0, size_t(passes[l].ido)};
  }

  ALWAYS_INLINE(void) next()
  {
    int l  = 0;
    off   += level[0].M;
    while (++level[l].j == level[l].p) {
      level[l].j  = 0;
      off        -= level[l].p * level[l].M;
      if (++l == levels) {
        off += 1;
        return;
      }
      off += level[l].M;
    }
  }
};

// The position of the composed real sweeps in the leaf blocks of a split transform. A sweep handles
// eight consecutive vectors of a leaf block at a time (a row) and goes through all leaf blocks
// before it takes the next row. The leaf blocks come in the order of their elements,
// J = j_1 + p_1*J'. A group is the p_1 blocks with the same J'. They are M_1 vectors apart, so a
// plain loop walks over them. `lower` gives the start of each group: it is the position in the
// levels below the top one. With a single level there is only one group.
struct LeafGroups
{
  int      count;  // the number of groups
  SplitPos lower;

  // goes to the first row of the first group; passes: one per level, as for SplitPos
  void init(const Pass* passes, int levels)
  {
    lower.init(passes + 1, levels - 1);
    count = 1;
    for (int l = 1; l < levels; ++l) count *= passes[l].ip;
  }

  // the first vector of the row in the first block of the group
  ALWAYS_INLINE(size_t) offset() const { return lower.off; }

  // only for a transform with several levels
  ALWAYS_INLINE(void) next_group() { lower.next(); }

  // To be called after the last group. With several levels, next_group() has then gone on to the
  // next vector of the first group, one of the eight.
  ALWAYS_INLINE(void) next_row(int levels) { lower.off += levels > 1 ? 7 : 8; }
};

// The drivers of the split transforms, and their sweeps.
//
// Each recursion has a function that is out of line. Without it, GCC would inline several levels of
// the recursion, and transform_long would be several times as long.
template <class L> struct Split
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  // The number of split levels of a DFT with these factors, whose elements have vec_per_elem
  // vectors. A block is split while it takes more than split_max bytes and its own blocks have two
  // passes or more. One number is enough for all blocks: those of a level have the same length and
  // the same factors.
  static int split_levels(const Factors& factors, int vec_per_elem, size_t split_max)
  {
    const size_t elem_bytes = vec_per_elem * sizeof(Vec);
    int          n          = factors.length;  // of a block of the lowest level
    int          levels     = 0;
    while (factors.count - levels > 2 && n * elem_bytes > split_max) {
      n /= factors.radix[levels];
      ++levels;
    }
    return levels;
  }

  // dst[p*m + j] = block j [m]: p blocks of M elements, each of vec_per_elem vectors (1 or 2)
  template <int vec_per_elem>
  static NEVER_INLINE(void) split_interleave(int p, int M, const Vec* src, Vec* dst)
  {
    for (int m = 0; m < M; ++m) {
      for (int j = 0; j < p; ++j) {
        const Vec* element = src + vec_per_elem * (size_t(j) * M + m);
        for (int v = 0; v < vec_per_elem; ++v) dst[v] = element[v];
        dst += vec_per_elem;
      }
    }
  }

  // block j [m] = src[p*m + j]: into p blocks of M elements, of one vector each
  static NEVER_INLINE(void) split_deinterleave(int p, int M, const Vec* src, Vec* dst)
  {
    if (sizeof(Vec) >= 16 && M % int(64 / sizeof(Vec)) == 0) {
      // vpl consecutive m of a block at a time: a whole 64-byte line of it,
      // which cores that read a line before a partial write of it do not read
      const int vpl = int(64 / sizeof(Vec));
      for (int m = 0; m < M; m += vpl) {
        for (int j = 0; j < p; ++j) {
          for (int k = 0; k < vpl; ++k) dst[size_t(j) * M + m + k] = src[size_t(k) * p + j];
        }
        src += size_t(vpl) * p;
      }
    } else {
      for (int m = 0; m < M; ++m) {
        for (int j = 0; j < p; ++j) dst[size_t(j) * M + m] = *src++;
      }
    }
  }

  // The transforms of the blocks of a split transform all end in x or all in y. This function
  // returns the array that holds res, the result of the last block, which starts at element
  // last.
  static Vec* split_array_of(const Vec* res, size_t last, Vec* x, Vec* y)
  {
    return res == x + last ? x : y;
  }

  // Ends the write streaming of the CPU. Some CPUs (Cortex-A78) detect that a sweep writes whole
  // cache lines one after the other. They then write the lines to memory, past their caches, and go
  // on with this in the passes after the sweep. But the output of a pass over a block has to stay
  // in the caches, because the next pass reads it. Stores that each write only a part of another
  // line, here on the stack, make such a CPU use its caches again. The drivers call this function
  // before each block. size is the number of vectors of the block.
  //
  // Not with a single split level, and not before small blocks. There, these CPUs are faster if
  // they go on with the write streaming (docs/tuning.md).
  static NEVER_INLINE(void) end_write_streaming(const Plan& plan, size_t size)
  {
    if (plan.levels == 1 || size * sizeof(Vec) < 256 * 1024) return;
    constexpr int line = 64, lines = 16, stores = 128;
    // GCC warns if nothing reads the array
    [[maybe_unused]] volatile char stack[lines * line];
    for (int k = 0; k < stores; ++k) stack[k % lines * line] = 0;
  }

  // The arguments of the split transforms below:
  //   plan      the plan of the whole transform
  //   first     The first pass of the block that the call transforms. Each pass before plan.leaf()
  //             belongs to one level: it splits a block into as many blocks as its radix, whose
  //             first pass is the next one of the plan. A block that starts with plan.leaf() is a
  //             leaf block. It is not split further, and has all passes from there to the end of
  //             the plan.
  //   composed  the transform moves its data in one sweep over all levels, not in one per level
  //
  // In a composed complex transform, which has two split levels or more, no level interleaves its
  // blocks. This saves a sweep over the array for each level below the top one. The last step of
  // the transform, split_cplx_last_composed, reads every element from its leaf block.

  // The complex DFT of in, which is a or b. The first pass writes b, and works in place if in is b.
  // This is only possible backward. Returns the array with the result: a if the DFTs of the leaf
  // blocks have an even number of passes, else b. If it is composed and split, it returns what
  // cfft_split_sub_ps returns, the blocks that are not interleaved.
  static NEVER_INLINE(Vec*) cfft_split_ps(const Plan& plan, const Pass* first, const Vec* in,
                                          Vec* a, Vec* b, Direction direction, bool composed)
  {
    const bool leaf = first == plan.leaf();
    if (in == b) {
      assert(direction == PFFFT_BACKWARD);
      SplitTop<L>::first_backward_pass_in_place(first->ip, first->ido, b, first->wa, first->flags);
      if (leaf) return Passes<L>::cfftf1_ps(first + 1, plan.end(), b, b, a, direction);
    } else {
      if (leaf) return Passes<L>::cfftf1_ps(first, plan.end(), a, a, b, direction);
      Passes<L>::cfft_pass_ps(*first, a, b, direction);
    }
    Vec* res = cfft_split_sub_ps(plan, first, b, a, b, direction, composed);
    if (composed) return res;
    Vec* out = Passes<L>::other(res, a, b);
    split_interleave<2>(first->ip, first->ido, res, out);
    return out;
  }

  // The DFTs of the blocks in top, the output of the first pass. top is b, or a if the first
  // pass could not write b. Returns the array with the results: b if the DFTs of the leaf blocks
  // have an even number of passes, else a. If the transform is composed, each level below this one
  // swaps the two, because it does not interleave.
  static Vec* cfft_split_sub_ps(const Plan& plan, const Pass* first, const Vec* top, Vec* a, Vec* b,
                                Direction direction, bool composed)
  {
    const size_t size = 2 * size_t(first->ido);  // the vectors of a block
    Vec*         res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      end_write_streaming(plan, size);
      res = cfft_split_ps(plan, first + 1, top + j * size, b + j * size, a + j * size, direction,
                          composed);
    }
    return split_array_of(res, (first->ip - 1) * size, a, b);
  }

  // The composed real transforms. The forward transform has one sweep that
  // deinterleaves, straight into the leaf blocks, and the backward one has one
  // sweep that interleaves them.
  //
  // With L split levels there are P = p_1*...*p_L leaf blocks. Leaf block
  // J = j_1 + p_1*(j_2 + p_2*(...)) is in block j_l at level l. It gets the
  // elements x[J + P*m]. SplitPos gives the position of element J + P*m.
  //
  // Each sweep also does the pass of the leaf blocks with ido == 1, the last one
  // of the plan. That is their first forward pass and their last backward one. If
  // the sweeps cannot do its radix, the transform is not composed (find_route).
  using SplitSweepRadices = RadixList<8, 4>;

  // The leaf blocks of the elements of in into dst, through the leaves' first pass, of radix r. A
  // row of a leaf block is one butterfly of radix 8 or two of radix 4.
  template <int r>
  static NEVER_INLINE(void) split_real_dein_composed(const Plan& plan, const Vec* RESTRICT in,
                                                     Vec* RESTRICT dst)
  {
    LeafGroups groups;
    groups.init(plan.first(), plan.levels);
    const int    p1    = plan.first()->ip;
    const size_t M1    = size_t(plan.first()->ido);  // the distance of the leaf blocks of a group
    const int    count = groups.count;
    const int    P     = p1 * count;  // the number of leaf blocks
    const int    l1    = plan.last()->l1;
    const size_t ls    = size_t(P) * l1;  // the distance of the inputs of a butterfly
    assert(l1 % (8 / r) == 0);
    for (int k = 0; k < l1; k += 8 / r) {
      const Vec* cc = in + size_t(P) * k;
      for (int group = 0; group < count; ++group) {
        // an offset, not a pointer: after the last block it is beyond the end of the array
        size_t at = groups.offset();
        for (int j = 0; j < p1; ++j, ++cc, at += M1) {
          Vec* ch = dst + at;
          if constexpr (r == 8) {
            RealPass<L, 8>::firstf(cc, ls, ch);
          } else {
            RealPass<L, 4>::firstf(cc, ls, ch, 1);
            RealPass<L, 4>::firstf(cc + P, ls, ch + 4, 1);
          }
        }
        if (plan.levels > 1) groups.next_group();
      }
      groups.next_row(plan.levels);
    }
  }

  // The inverse: the elements of out from the leaf blocks in src, through the leaves' last pass, of
  // radix r
  template <int r>
  static NEVER_INLINE(void) split_real_inter_composed(const Plan& plan, const Vec* RESTRICT src,
                                                      Vec* RESTRICT out)
  {
    LeafGroups groups;
    groups.init(plan.first(), plan.levels);
    const int    p1    = plan.first()->ip;
    const size_t M1    = size_t(plan.first()->ido);  // the distance of the leaf blocks of a group
    const int    count = groups.count;
    const int    P     = p1 * count;  // the number of leaf blocks
    const int    l1    = plan.last()->l1;
    const size_t ls    = size_t(P) * l1;  // the distance of the outputs of a butterfly
    assert(l1 % (8 / r) == 0);
    for (int k = 0; k < l1; k += 8 / r) {
      Vec* ch = out + size_t(P) * k;
      for (int group = 0; group < count; ++group) {
        size_t at = groups.offset();
        for (int j = 0; j < p1; ++j, ++ch, at += M1) {
          const Vec* cc = src + at;
          if constexpr (r == 8) {
            RealPass<L, 8>::firstb(cc, ch, ls);
          } else {
            RealPass<L, 4>::firstb(cc, 1, ch, ls);
            RealPass<L, 4>::firstb(cc + 4, 1, ch + P, ls);
          }
        }
        if (plan.levels > 1) groups.next_group();
      }
      groups.next_row(plan.levels);
    }
  }

  // The composed forward transform after its sweep: the other passes of the leaf blocks, which are
  // in x, and then the passes of the levels above. Returns the array with the result, x or y.
  static NEVER_INLINE(Vec*) rfftf_split_up_ps(const Plan& plan, const Pass* first, Vec* x, Vec* y)
  {
    if (first == plan.leaf()) return Passes<L>::rfftf1_ps(first, plan.end() - 1, x, x, y);
    const size_t size = first->ido;
    Vec*         res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      end_write_streaming(plan, size);
      res = rfftf_split_up_ps(plan, first + 1, x + j * size, y + j * size);
    }
    const Vec* in  = split_array_of(res, (first->ip - 1) * size, x, y);
    Vec*       out = Passes<L>::other(in, x, y);
    Passes<L>::template rfft_pass_ps<PFFFT_FORWARD>(*first, in, out, first->flags);
    return out;
  }

  // The composed backward transform of x before its sweep: the passes of the levels, and then the
  // passes of the leaf blocks without the last one. Returns the array with the results, x or y.
  static NEVER_INLINE(Vec*) rfftb_split_down_ps(const Plan& plan, const Pass* first, Vec* x, Vec* y)
  {
    if (first == plan.leaf()) return Passes<L>::rfftb1_ps(first, plan.end() - 1, x, x, y);
    Passes<L>::template rfft_pass_ps<PFFFT_BACKWARD>(*first, x, y, first->flags);
    const size_t size = first->ido;
    Vec*         res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      end_write_streaming(plan, size);
      res = rfftb_split_down_ps(plan, first + 1, y + j * size, x + j * size);
    }
    return split_array_of(res, (first->ip - 1) * size, x, y);
  }

  // The real forward FFT of in, which must not be a. Returns the array with the result: a if the
  // FFTs of the leaf blocks have an odd number of passes, else b. If the transform is composed and
  // has an odd number of levels, it is the other one (Route::composed_flip).
  static NEVER_INLINE(Vec*) rfftf_split_ps(const Plan& plan, const Pass* first, const Vec* in,
                                           Vec* a, Vec* b, bool composed)
  {
    if (first == plan.leaf()) return Passes<L>::rfftf1_ps(first, plan.end(), in, a, b);
    assert(in != a);
    if (composed) {
      SplitSweepRadices::dispatch(plan.last()->ip, [&](auto R) ALWAYS_INLINE_LAMBDA {
        split_real_dein_composed<R>(plan, in, a);
      });
      return rfftf_split_up_ps(plan, first, a, b);
    }
    split_deinterleave(first->ip, first->ido, in, a);
    const size_t size = first->ido;
    const Vec*   res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      end_write_streaming(plan, size);
      res = rfftf_split_ps(plan, first + 1, a + j * size, b + j * size, a + j * size, composed);
    }
    const Vec* blocks = split_array_of(res, (first->ip - 1) * size, a, b);
    Vec*       out    = Passes<L>::other(blocks, a, b);
    Passes<L>::template rfft_pass_ps<PFFFT_FORWARD>(*first, blocks, out, first->flags);
    return out;
  }

  // The real backward FFT of a. Returns the array with the result: a if the FFTs of the leaf blocks
  // have an even number of passes, else b. If the transform is composed and has an odd number of
  // levels, it is the other one.
  static NEVER_INLINE(Vec*) rfftb_split_ps(const Plan& plan, const Pass* first, Vec* a, Vec* b,
                                           bool composed)
  {
    if (first == plan.leaf()) return Passes<L>::rfftb1_ps(first, plan.end(), a, a, b);
    if (composed) {
      Vec* leaves = rfftb_split_down_ps(plan, first, a, b);
      Vec* out    = Passes<L>::other(leaves, a, b);
      SplitSweepRadices::dispatch(plan.last()->ip, [&](auto R) ALWAYS_INLINE_LAMBDA {
        split_real_inter_composed<R>(plan, leaves, out);
      });
      return out;
    }
    Passes<L>::template rfft_pass_ps<PFFFT_BACKWARD>(*first, a, b, first->flags);
    const size_t size = first->ido;
    Vec*         res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      end_write_streaming(plan, size);
      res = rfftb_split_ps(plan, first + 1, b + j * size, a + j * size, composed);
    }
    const Vec* blocks = split_array_of(res, (first->ip - 1) * size, a, b);
    Vec*       out    = Passes<L>::other(blocks, a, b);
    split_interleave<1>(first->ip, first->ido, blocks, out);
    return out;
  }

  // The first pass of a complex transform of p*M elements, from in to ch, with the step before it.
  // The mode uninterleave is for the forward transform, which does not use e, tmp and chunk. The
  // other modes are for the backward one. They preprocess chunk bytes of each block at a time, into
  // tmp. It has room for p*chunk bytes, or for 2*p*M vectors if that is less, and is neither in nor
  // ch.
  static NEVER_INLINE(void) split_top_ps(const Pass& pass, SplitTopMode mode, const Vec* in,
                                         Vec* ch, const Vec* e, Vec* tmp, size_t chunk)
  {
    assert(SplitTop<L>::fused(pass.ip, pass.ido));
    assert(in != ch || mode != SplitTopMode::reorder_preprocess);
    SplitTop<L>::call(pass.ip, mode, pass.ido, in, ch, pass.wa, e, tmp, chunk, pass.flags);
  }

  // split_top_ps for a backward transform in place. There is no third array for the chunks, so they
  // are on the stack. in and ch are the two arrays of the transform. With the mode preprocess they
  // can be the same one.
  //
  // The function is out of line. Inline, the array on the stack would be in the frame of every
  // transform, and each call would probe the stack. Short transforms are slower then
  // (docs/tuning.md).
  static NEVER_INLINE(void) split_top_stack_ps(const Pass& pass, SplitTopMode mode, const Vec* in,
                                               Vec* ch, const Vec* e)
  {
    alignas(Ops::stack_align) Vec stk[SplitTop<L>::stack_bytes / sizeof(Vec)];
    split_top_ps(pass, mode, in, ch, e, stk, SplitTop<L>::stack_bytes / SplitTop<L>::max_radix);
  }
};

}  // namespace

#endif  // PFFFT_FFT_SPLIT_HPP
