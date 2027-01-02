// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief Long transforms: they are split into blocks that fit in the cache, and this file runs the
passes of these blocks.

**Why.** In a transform that is not split, each pass reads one whole array and writes another one.
If the two arrays do not fit in the cache, every pass has to load them from memory. A split
transform goes through the whole array only three or four times. The rest of the work is done in
blocks that stay in the cache. Transforms are split if their arrays are larger than the thresholds
`split_max_real` and `split_max_complex` (`pffft_tuning_t`). The best values differ a lot between
CPUs (docs/tuning.md). The layout with four lanes can split all transforms. The one with eight lanes
can split complex transforms if the backend allows it (`L::has_split`), and never real ones. With
`PFFFT_DISABLE_LONG_TRANSFORMS`, no layout splits. docs/glossary.md explains the terms.

**One level.** Take a transform of n = p*M elements in each lane. The pass of radix p for which `l1`
is 1 combines p Fourier transforms of length M into one of length n, or divides one into p. Each of
the p transforms has its elements next to each other in memory, in a block of M elements. So the
blocks can be transformed one after the other:

    complex transforms, real backward       real forward
    1. the pass of radix p                  1. a sweep that sorts the elements into the blocks
    2. the transforms of the p blocks       2. the transforms of the p blocks
    3. a sweep that merges the blocks       3. the pass of radix p

The passes in the left column are of the kind "decimation in frequency", the ones in the right
column of the kind "decimation in time". With w_n = exp(sign * 2*pi*i/n), the left column computes
the transform X of x as follows:

    1.  block_j[m]  = w_n^(j*m) * sum over a of  w_p^(a*j) * x[m + a*M]
    2.  the transform of block_j gives the values  Y_j[m]
    3.  X[j + p*m]  = Y_j[m]

Step 3 is called "interleave" in the names of the functions: block 0 gives the elements 0, p, 2p and
so on, block 1 the elements 1, p+1, 2p+1 and so on. The first step of the right column is the
reverse, "deinterleave": block_j[m] = x[j + p*m].

**More levels.** A block that is still too large is split in the same way, by the next pass of the
plan. Each such division is a level. A block that is not split again is a leaf block. For example, a
complex transform with the radices [5, 4, 4, 4, 8] and two levels has 5 blocks at level 1, and each
of them has 4 leaf blocks. Each leaf block is transformed by the last three passes, of radix 4, 4
and 8. The functions below call themselves for the next level. The argument `first` says at which
pass of the plan a call begins.

**The results have the same bits as without the split.** The passes are the same, and only the order
in which they compute the elements is another one. The twiddles are the same too, because those of a
pass depend only on `ip*ido`. There is one exception: split complex transforms that begin with radix
8 have other factors than without the split (`split_factors()`), so their last bits differ.

**One sweep for all levels ("composed").** In the scheme above, each level has a sweep that only
moves elements: step 3 in the left column, step 1 in the right one. So with three levels, each
element is moved three times. A composed transform has one sweep that moves each element directly
between its final place and its place in the leaf blocks. `SplitPos` below computes the places. With
many leaf blocks, this sweep has many streams, which is slower on some CPUs. So a transform is
composed only if it has fewer leaf blocks than the threshold `split_level_sweeps_min_real` or
`split_level_sweeps_min_complex`. `Setup::find_route()` has the other conditions.

**The sweeps also do other work,** so that the transform needs fewer sweeps:
- The first pass of a complex transform is fused with the step before it (`split_top.hpp`).
- The last sweep of a complex transform is fused with the step after it. This is `split_cplx_last()`
  in `steps/steps_complex.hpp`, or `split_cplx_last_composed()` in a composed transform.
- The sweep of a composed real transform also does one pass of the leaf blocks
  (`split_real_dein_composed()`, `split_real_inter_composed()`).

**Why not the four-step algorithm?** This well-known method for long transforms goes through the
memory in large steps. That is much slower than the streams here, which read and write one address
after the other (docs/tuning.md, "Choices that are the same on all CPUs").

`Transform::transform_long()` in `transform.hpp` calls the functions of this file, and the steps
before and after them.
*/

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

namespace {

/**
A place in the leaf blocks of a composed transform. It goes through the elements in their final
order, 0, 1, 2 and so on, and says for each of them where it is in the leaf blocks.

With L levels of the radices p_1 to p_L, each element number K can be written as

    K = j_1 + p_1*(j_2 + p_2*(... + p_L*m)),    0 <= j_l < p_l

Then the element is in block j_1 of level 1, there in block j_2 of level 2 and so on, and in the
leaf block it is element m. If M_l is the length of a block of level l, the place in the array is

    off = j_1*M_1 + ... + j_L*M_L + m

For example, with 24 elements, p_1 = 2 (M_1 = 12) and p_2 = 3 (M_2 = 4):

    K      0   1   2   3   4   5   6   7   ...   23
    j_1    0   1   0   1   0   1   0   1          1
    j_2    0   0   1   1   2   2   0   0          2
    m      0   0   0   0   0   0   1   1          3
    off    0  12   4  16   8  20   1  13         23
*/
struct SplitPos
{
  /// The state of one level. `p` and `M` are the radix and the `ido` of its pass.
  ///
  /// Two simpler forms of this struct lead to worse machine code. If it had a pointer to the plan
  /// instead of copies of `p` and `M`, Clang would load this pointer from the stack several times
  /// per block on x86. If `SplitPos` had three arrays, one each for `p`, `j` and `M`, GCC would
  /// make vector code of the loop in `init()`, which has only a few steps.
  struct Level
  {
    /// The radix, and the number of the current block in this level.
    int p, j;

    /// The number of elements in a block of this level.
    size_t M;
  };

  /// The levels. Only the first `levels` are used.
  Level level[Factors::max_count];

  /// The number of levels.
  int levels;

  /// The place of the current element, counted in elements: 2 vectors in a complex transform, 1
  /// vector in a real one.
  size_t off;

  /// Goes to element 0.
  /// @param passes  the passes of the levels, from the top level down
  /// @param count   the number of levels
  void init(const Pass* passes, int count)
  {
    levels = count;
    off    = 0;
    for (int l = 0; l < levels; ++l) level[l] = {passes[l].ip, 0, size_t(passes[l].ido)};
  }

  /// Goes to the next element. There must be at least one level.
  ALWAYS_INLINE(void) next()
  {
    // As with the digits of a number: count up j_1. If it reaches p_1, set it to 0 and count up
    // j_2, and so on. If all have overflowed, the next element is one place further in the first
    // leaf block.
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

/**
The place of a composed real transform in its leaf blocks, for the sweeps
`split_real_dein_composed()` and `split_real_inter_composed()`.

Such a sweep handles eight consecutive vectors of a leaf block at a time: first the vectors 0 to 7
of all leaf blocks, then the vectors 8 to 15 of all leaf blocks, and so on.

It does not visit the leaf blocks in their order in the array. It starts with the leaf block that
has element 0 of the transform, then comes the one that has element 1, and so on. This means that
j_1 changes first (see `SplitPos`). So p_1 leaf blocks that follow each other in this order have a
constant distance, M_1 vectors. They are called a group, and a simple loop walks over them. This
struct only gives the start of each group.

For example, with p_1 = 2, p_2 = 3 and leaf blocks of 16 vectors, the leaf blocks start at 0, 16,
32, 48, 64 and 80, and M_1 is 48. The sweep visits these places:

                      group 0     group 1     group 2
    first eight        0, 48      16, 64      32, 80
    second eight       8, 56      24, 72      40, 88
*/
struct LeafGroups
{
  /// The number of groups. With one level there is only one.
  int count;

  /// The place in the levels below the top one. In a group, only j_1 changes, so this is the start
  /// of the group.
  SplitPos lower;

  /// Goes to the first eight vectors of the first group.
  /// @param passes  the passes of the levels, from the top level down
  /// @param levels  the number of levels
  void init(const Pass* passes, int levels)
  {
    lower.init(passes + 1, levels - 1);
    count = 1;
    for (int l = 1; l < levels; ++l) count *= passes[l].ip;
  }

  /// Finds the current eight vectors of the first leaf block in the current group.
  /// @returns the number of the first of them, counted from the start of the array of leaf blocks
  ALWAYS_INLINE(size_t) offset() const { return lower.off; }

  /// Goes to the next group. Not for a transform with a single level.
  ALWAYS_INLINE(void) next_group() { lower.next(); }

  /// Goes back to the first group, and there to the next eight vectors of the leaf blocks. To be
  /// called after the last group.
  ///
  /// With several levels, `next_group()` has been called after the last group too. That has gone
  /// back to the first group, one vector further. So only seven vectors are missing.
  ///
  /// @param levels  the number of levels
  ALWAYS_INLINE(void) next_eight(int levels) { lower.off += levels > 1 ? 7 : 8; }
};

/**
The functions that run the passes of split transforms, and the sweeps between them.

The functions share these parameters:

    plan      the plan of the whole transform
    first     the first pass of the block that the call transforms. If it is one of the passes
              before plan.leaf(), it splits this block into as many blocks as its radix, and their
              first pass is first + 1. If it is plan.leaf(), the block is a leaf block. Then it is
              not split, and is transformed by all passes from there to the end of the plan.
    composed  true if the transform moves its data in one sweep for all levels

Most functions also get two arrays, which the passes write in turn. They return the one with the
result. Which one it is depends on the number of passes and levels, and is the same for all blocks
of a level.

Functions that call themselves are not inlined. Otherwise GCC would inline several levels of such
calls, and `transform_long()` would become several times as long.

@tparam L  the layout. `L::has_split` must be true, and `L::has_split_real` for the real transforms.
*/
template <class L> struct Split
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// Computes how many levels a transform is split into. A block is split as long as it takes more
  /// than `split_max` bytes and its parts have at least two passes left. All blocks of a level have
  /// the same length and the same factors, so one number is enough.
  /// @param factors       the factors of the length in one lane
  /// @param vec_per_elem  the vectors of an element: 1 in a real transform, 2 in a complex one
  /// @param split_max     the size in bytes of the largest block that is not split
  /// @returns the number of levels, or 0 if the transform is not split
  static int split_levels(const Factors& factors, int vec_per_elem, size_t split_max)
  {
    const size_t elem_bytes = vec_per_elem * sizeof(Vec);
    int          n          = factors.length;  // the length of a block of the lowest level so far
    int          levels     = 0;
    while (factors.count - levels > 2 && n * elem_bytes > split_max) {
      // With eight lanes, a plan can end with the radices 2 and 6. There is no kernel that can do
      // the pass of radix 2 in place, so these two do not become a leaf block. This also keeps the
      // rows of the first pass at a multiple of eight elements, which SplitTop needs: without it,
      // the factors [4, 2, 6] would give rows of 12.
      if (L::lanes == 8 && factors.radix[levels + 1] == 2) break;
      n /= factors.radix[levels];
      ++levels;
    }
    return levels;
  }

  /// Blocks of more bytes than this get another factor 8 if the number of levels stays the same
  /// (`split_factors()`). Intel's CPUs were slower with larger blocks there, although these fit
  /// into the L2 caches of the Xeons (docs/tuning.md).
  static constexpr size_t large_block_bytes = 524288;

  /**
  Chooses the factors of a complex transform that begins with radix 8 if it is split. Only for
  layouts with `L::has_split_radix8`.

  If the transform is split, its first factors are the radices of the levels. A factor 8 there makes
  the blocks smaller than a factor 4 or 5, and with factors 8 a transform can have fewer levels or
  passes.

  A split transform gets one factor 8. There is one exception: if the transform has one level with
  and without the factor, the factor must save a pass. Otherwise it was not faster. The transform
  gets more factors 8 if this saves levels, or if its blocks would be larger than
  `large_block_bytes` and the number of levels stays the same.

  The other factors are those that `factorize_complex()` chooses for the rest of the length.

  For example, a length of 32768 elements is [4, 4, 4, 4, 4, 4, 8]. If it needs blocks of 2048
  elements, these factors give two levels, 4 and 4. With a factor 8, the list is [8, 4, 4, 4, 4, 4].
  It has two levels too, 8 and 4, and blocks of 1024 elements. If blocks of 4096 elements are small
  enough, the factor 8 saves a level.

  After the factors 8, the length must still be a multiple of the number of lanes. `SplitTop` needs
  this, and it also means that the rest of the list never has a single factor 2 before its last
  factor.

  @param factors    the factors that `factorize_complex()` chose for the length
  @param split_max  the size in bytes of the largest array that is not split
  @returns the new factors, or the same ones
  */
  static Factors split_factors(Factors factors, size_t split_max)
  {
    static_assert(L::has_split_radix8, "no kernels for these factors");
    const int n      = factors.length;
    int       levels = split_levels(factors, 2, split_max);
    if (!levels) return factors;
    for (int eights = 1; n % (L::lanes << 3 * eights) == 0; ++eights) {
      Factors with_eights = factorize_complex<L>(n >> 3 * eights);
      for (int k = 0; k < eights; ++k) with_eights.prepend_eight();
      const int l = split_levels(with_eights, 2, split_max);
      if (l < eights) break;  // a factor 8 behind the levels
      const bool faster = eights == 1 ? l > 1 || with_eights.count < factors.count
                                      : split_levels(factors, 2, large_block_bytes) > levels;
      if (l < levels || (l == levels && faster)) {
        factors = with_eights;
        levels  = l;
      }
    }
    return factors;
  }

  /**
  Merges p blocks: `dst[p*m + j] = block j [m]`. For example, with p = 3 and M = 2:

      src    a0 a1 | b0 b1 | c0 c1
      dst    a0 b0 c0 a1 b1 c1

  @tparam vec_per_elem  the vectors of an element: 1 in a real transform, 2 in a complex one
  @param p              the number of blocks
  @param M              the number of elements in a block
  @param src            the blocks, one after the other
  @param dst            the result, another array
  */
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

  /// Sorts the elements of a real transform into p blocks: `block j [m] = src[p*m + j]`. This is
  /// the reverse of `split_interleave<1>()`.
  /// @param p    the number of blocks
  /// @param M    the number of vectors in a block
  /// @param src  the elements
  /// @param dst  the blocks, one after the other, in another array
  static NEVER_INLINE(void) split_deinterleave(int p, int M, const Vec* src, Vec* dst)
  {
    if (sizeof(Vec) >= 16 && M % int(64 / sizeof(Vec)) == 0) {
      // Write a whole cache line of 64 bytes of a block at a time. Many CPUs load a line from
      // memory before they write a part of it, but not if the whole line is written. vpl is the
      // number of vectors per line. Smaller vectors than 16 bytes exist only in layouts that cannot
      // split.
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

  /// Finds the array in which the transforms of the blocks have ended. All blocks of a level end in
  /// the same array.
  /// @param res   the result of the last block
  /// @param last  where the last block starts in its array, counted in vectors
  /// @param x, y  the two arrays
  /// @returns x or y
  static Vec* split_array_of(const Vec* res, size_t last, Vec* x, Vec* y)
  {
    return res == x + last ? x : y;
  }

  /**
  Makes the CPU use its caches again after a sweep.

  Some CPUs, such as the Cortex-A78, notice that a sweep writes whole cache lines one after the
  other. They then write the lines to memory and do not keep them in their caches ("write
  streaming"). They go on with this in the passes after the sweep. But the output of a pass over a
  block has to stay in the caches, because the next pass reads it. This function writes to a small
  array on the stack. Each of its stores writes only a part of a line, and always of another line
  than the store before. This ends the write streaming.

  The other functions call this one before each block. It does nothing if the transform has only one
  level, or if the blocks are small. In these cases, such a CPU is faster if it goes on with the
  write streaming (docs/tuning.md, "Choices that are the same on all CPUs").

  @param plan  the plan of the transform
  @param size  the number of vectors in a block
  */
  static NEVER_INLINE(void) end_write_streaming(const Plan& plan, size_t size)
  {
    if (plan.levels == 1 || size * sizeof(Vec) < 256 * 1024) return;
    constexpr int line = 64, lines = 16, stores = 128;
    // volatile: the compiler must not remove the stores. maybe_unused: GCC warns that nothing reads
    // the array.
    [[maybe_unused]] volatile char stack[lines * line];
    for (int k = 0; k < stores; ++k) stack[k % lines * line] = 0;
  }

  /**
  Transforms a block of a complex transform, or the whole one.

  If the block is not a leaf block, the function runs its first pass, calls `cfft_split_sub_ps()`
  for the smaller blocks, and merges them by `split_interleave()`. A composed transform does not
  merge them, because its last step, `split_cplx_last_composed()`, takes every element directly from
  its leaf block. This saves a sweep over the array for each level below the top one.

  The first pass reads `in` and writes `b`. If `in` is `b`, it works in place. This is possible only
  in a backward transform.

  @param plan       the plan
  @param first      the first pass of the block
  @param in         the block. It is in `a` or in `b`.
  @param a, b       the two arrays, from the start of this block on
  @param direction  forward or backward
  @param composed   whether the transform is composed. Such a transform has two levels or more.
  @returns the array with the result: `a` if a leaf block has an even number of passes, else `b`. If
           the transform is composed and the block is split, the result is that of
           `cfft_split_sub_ps()`: the smaller blocks, not merged.
  */
  static NEVER_INLINE(Vec*) cfft_split_ps(const Plan& plan, const Pass* first, const Vec* in,
                                          Vec* a, Vec* b, Direction direction, bool composed)
  {
    const bool leaf = first == plan.leaf();
    if (in == b) {
      assert(direction == PFFFT_BACKWARD);
      if (SplitTop<L>::is_radix8(first->ip))
        SplitTop<L>::pass8(first->ido, b, b, first->wa, first->flags, direction);
      else
        SplitTop<L>::first_backward_pass_in_place(first->ip, first->ido, b, first->wa,
                                                  first->flags);
      if (leaf) return Passes<L>::cfftf1_ps(first + 1, plan.end(), b, b, a, sign_of(direction));
    } else {
      if (leaf) return Passes<L>::cfftf1_ps(first, plan.end(), a, a, b, sign_of(direction));
      if (SplitTop<L>::is_radix8(first->ip))
        SplitTop<L>::pass8(first->ido, a, b, first->wa, first->flags, direction);
      else Passes<L>::cfft_pass_ps(*first, a, b, sign_of(direction));
    }
    Vec* res = cfft_split_sub_ps(plan, first, b, a, b, direction, composed);
    if (composed) return res;
    Vec* out = Passes<L>::other(res, a, b);
    split_interleave<2>(first->ip, first->ido, res, out);
    return out;
  }

  /**
  Transforms the smaller blocks into which the pass `first` has split a block.

  @param plan       the plan
  @param first      the pass that has split the block
  @param top        the output of this pass. In most cases it is in `b`. It is in `a` only in an
                    ordered backward transform in place, where the reorder could not write `b`
                    (`Transform::split_cplx()`).
  @param a, b       the two arrays, from the start of the split block on. For the smaller blocks
                    they change places: their input is in `b`, so their first pass writes `a`.
  @param direction  forward or backward
  @param composed   whether the transform is composed
  @returns the array with the results: `b` if a leaf block has an even number of passes, else `a`.
           In a composed transform, each further level below exchanges the two, because this level
           does not merge its blocks.
  */
  static Vec* cfft_split_sub_ps(const Plan& plan, const Pass* first, const Vec* top, Vec* a, Vec* b,
                                Direction direction, bool composed)
  {
    const size_t size = 2 * size_t(first->ido);  // the vectors of a smaller block
    Vec*         res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      end_write_streaming(plan, size);
      res = cfft_split_ps(plan, first + 1, top + j * size, b + j * size, a + j * size, direction,
                          composed);
    }
    return split_array_of(res, (first->ip - 1) * size, a, b);
  }

  /**
  The radices of the passes that the sweeps of a composed real transform can do.

  A composed real transform has one sweep between the array that is not split and the leaf blocks.
  This sweep also does one pass of the leaf blocks, the last one of the plan, whose `ido` is 1. The
  forward transform runs the plan from its end, so there the sweep comes first and does the first
  pass. In the backward transform, the sweep comes last and does the last pass. If the last radix of
  the plan is not in this list, `Setup::find_route()` does not compose the transform.
  */
  using SplitSweepRadices = RadixList<8, 4>;

  /**
  The first sweep of a composed forward real transform. It takes the elements in their order in the
  input, runs a pass of the leaf blocks, and writes its output into the leaf blocks. This is the
  last pass of the plan (`plan.last()`), because the forward real transform runs the plan from its
  end.

  With P leaf blocks, the elements J, J + P, J + 2*P and so on of the input belong to the same leaf
  block. The code visits the leaf blocks in the order of J. This is not their order in the array: in
  the names of `SplitPos`, J is j_1 + p_1*j_2 + p_1*p_2*j_3 + ..., and the leaf block starts at
  j_1*M_1 + j_2*M_2 + ... in the array.

  The inputs of butterfly k of the pass are

      in[J + P*(k + i*l1)],    i = 0 ... r-1,    k = 0 ... l1-1

  They have the distance P*l1. `l1` is the value in the plan. In a split transform, it counts only
  inside a leaf block (`Setup::pass_plan()`): a leaf block has r*l1 elements. The r outputs of the
  butterfly are next to each other in the leaf block. The sweep writes eight vectors of a leaf block
  at a time: the output of one butterfly of radix 8, or of two butterflies of radix 4
  (`LeafGroups`).

  @tparam r    the radix of this pass, 8 or 4
  @param plan  the plan
  @param in    the input
  @param dst   the leaf blocks, another array
  */
  template <int r>
  static NEVER_INLINE(void) split_real_dein_composed(const Plan& plan, const Vec* RESTRICT in,
                                                     Vec* RESTRICT dst)
  {
    LeafGroups groups;
    groups.init(plan.first(), plan.levels);
    // a group has p1 leaf blocks, which are M1 vectors apart
    const int    p1    = plan.first()->ip;
    const size_t M1    = size_t(plan.first()->ido);
    const int    count = groups.count;
    const int    P     = p1 * count;  // the number of leaf blocks
    const int    l1    = plan.last()->l1;
    const size_t ls    = size_t(P) * l1;  // the distance of the inputs of a butterfly
    assert(l1 % (8 / r) == 0);
    for (int k = 0; k < l1; k += 8 / r) {
      const Vec* cc = in + size_t(P) * k;
      for (int group = 0; group < count; ++group) {
        // an index and not a pointer: after the last block it is beyond the end of the array
        size_t at = groups.offset();
        for (int j = 0; j < p1; ++j, ++cc, at += M1) {
          Vec* ch = dst + at;
          if constexpr (r == 8) {
            RealPass<L, 8>::firstf(cc, ls, ch);
          } else {
            // the last argument is the `ido` of this pass
            RealPass<L, 4>::firstf(cc, ls, ch, 1);
            RealPass<L, 4>::firstf(cc + P, ls, ch + 4, 1);
          }
        }
        if (plan.levels > 1) groups.next_group();
      }
      groups.next_eight(plan.levels);
    }
  }

  /**
  The last sweep of a composed backward real transform. It is the reverse of
  `split_real_dein_composed()`: it reads the leaf blocks, runs their last pass (`plan.last()`), and
  writes the outputs to their places in the final order.

  @tparam r    the radix of this pass, 8 or 4
  @param plan  the plan
  @param src   the leaf blocks, before their last pass
  @param out   the result, another array
  */
  template <int r>
  static NEVER_INLINE(void) split_real_inter_composed(const Plan& plan, const Vec* RESTRICT src,
                                                      Vec* RESTRICT out)
  {
    LeafGroups groups;
    groups.init(plan.first(), plan.levels);
    // a group has p1 leaf blocks, which are M1 vectors apart
    const int    p1    = plan.first()->ip;
    const size_t M1    = size_t(plan.first()->ido);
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
            // the second argument is the `ido` of this pass
            RealPass<L, 4>::firstb(cc, 1, ch, ls);
            RealPass<L, 4>::firstb(cc + 4, 1, ch + P, ls);
          }
        }
        if (plan.levels > 1) groups.next_group();
      }
      groups.next_eight(plan.levels);
    }
  }

  /**
  Runs the rest of a composed forward real transform, after its sweep: the other passes of the leaf
  blocks, and then the pass of each level, from the lowest level to the top.

  @param plan   the plan
  @param first  the first pass of the block in the order of the plan. The forward transform runs it
                last.
  @param x      the block, as the sweep has written it
  @param y      the same place in the other array
  @returns the array with the result, x or y. The passes write y and x in turn, y first. A block
           goes through all passes of a leaf block but the one that the sweep has done, and through
           one pass for each level from the lowest up to that of `first`. The result is in x if this
           number is even.
  */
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

  /**
  Runs a composed backward real transform up to its sweep: the pass of each level, from the top to
  the lowest level, and then the passes of the leaf blocks without the last one.

  @param plan   the plan
  @param first  the first pass of the block
  @param x      the block
  @param y      the same place in the other array
  @returns the array with the leaf blocks, x or y. The passes write y and x in turn, y first. A
           block goes through one pass for each level from that of `first` down, and through all
           passes of a leaf block but the last one. The result is in x if this number is even.
  */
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

  /**
  Runs the passes of a forward real transform, or of one of its blocks.

  @param plan      the plan
  @param first     the first pass of the block in the order of the plan. The forward transform runs
                   it last.
  @param in        the input. It must not be `a`. For a leaf block, it is `b`.
  @param a, b      the two arrays that the passes write, from the start of this block on
  @param composed  whether the transform is composed
  @returns the array with the result: `a` if a leaf block has an odd number of passes, else `b`. In
           a composed transform with an odd number of levels, it is the other one
           (`Route::composed_flip`).
  */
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

  /**
  Runs the passes of a backward real transform, or of one of its blocks.

  @param plan      the plan
  @param first     the first pass of the block
  @param a         the input, and one of the arrays that the passes write
  @param b         the other array that the passes write
  @param composed  whether the transform is composed
  @returns the array with the result: `a` if a leaf block has an even number of passes, else `b`. In
           a composed transform with an odd number of levels, it is the other one.
  */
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

  /**
  Runs the first pass of a complex transform, fused with the step before it (`split_top.hpp`).

  @param pass   the first pass of the plan
  @param mode   the step before the pass: `uninterleave` in a forward transform, `preprocess` or
                `reorder_preprocess` in a backward one
  @param in     the input of this step
  @param ch     the output of the pass. It can be the same array as `in`, except in the mode
                `reorder_preprocess`.
  @param e      the twiddles between the lanes. Not used in the mode `uninterleave`.
  @param tmp    an array for intermediate results. It is neither `in` nor `ch`, and has room for
                p*chunk bytes, where p is the radix of the pass. An array as large as `in` is always
                enough. Not used in the mode `uninterleave` and with radix 8.
  @param chunk  the pass has p input rows. The step computes a chunk of each row, so many bytes, and
                writes it to `tmp`. Then the pass reads these p chunks, and the step goes on with
                the next ones (`split_top.hpp`). Not used in the mode `uninterleave` and with
                radix 8.
  */
  static NEVER_INLINE(void) split_top_ps(const Pass& pass, SplitTopMode mode, const Vec* in,
                                         Vec* ch, const Vec* e, Vec* tmp, size_t chunk)
  {
    assert(SplitTop<L>::fused(pass.ip, pass.ido));
    assert(in != ch || mode != SplitTopMode::reorder_preprocess);
    if (SplitTop<L>::is_radix8(pass.ip))
      SplitTop<L>::call8(mode, pass.ido, in, ch, pass.wa, e, pass.flags);
    else SplitTop<L>::call(pass.ip, mode, pass.ido, in, ch, pass.wa, e, tmp, chunk, pass.flags);
  }

  /**
  Runs `split_top_ps()` for a backward transform in place.

  `in` and `ch` are then the two arrays of the transform, so there is no third one for the
  intermediate results. They are on the stack, in smaller chunks. Radix 8 needs no array for them,
  so it does not use this function.

  The function is not inlined. Otherwise the array on the stack would belong to every transform, and
  each call of a transform would have to check that the stack is large enough. Short transforms
  would then be slower (docs/tuning.md, "Choices that are the same on all CPUs").

  @param pass  the first pass of the plan
  @param mode  `preprocess` or `reorder_preprocess`
  @param in    the spectrum
  @param ch    the output of the pass. In the mode `preprocess`, it can be the same array as `in`.
  @param e     the twiddles between the lanes
  */
  static NEVER_INLINE(void) split_top_stack_ps(const Pass& pass, SplitTopMode mode, const Vec* in,
                                               Vec* ch, const Vec* e)
  {
    alignas(Ops::stack_align) Vec stk[SplitTop<L>::stack_bytes / sizeof(Vec)];
    split_top_ps(pass, mode, in, ch, e, stk, SplitTop<L>::stack_bytes / SplitTop<L>::max_radix);
  }
};

}  // namespace

#endif  // PFFFT_FFT_SPLIT_HPP
