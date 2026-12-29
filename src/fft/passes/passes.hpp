// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The passes of a transform: the plan, and Passes, the drivers that run a range of the plan.
//
// Contract: The input of a driver may be one of the work arrays. The passes write work1 and work2
// in turn, and the drivers return the one with the result (PassArrays). cfftf_interleaved_ps and
// cfftb_interleaved_ps include the sweep that uninterleaves the input or interleaves the output.

#ifndef PFFFT_FFT_PASSES_PASSES_HPP
#define PFFFT_FFT_PASSES_PASSES_HPP

#include "../../pffft_config.h"
#include "../direction.hpp"
#include "../factors.hpp"
#include "../layout.hpp"
#include "../split_top.hpp"
#include "pass_policy.hpp"
#include "radix.hpp"
#include "radix_complex_2_to_5.hpp"
#include "radix_complex_8_6.hpp"
#include "radix_real_2_3.hpp"
#include "radix_real_4.hpp"
#include "radix_real_5_8_6.hpp"

#include <cassert>

namespace {

// One pass of a transform: the arguments of its kernel, apart from the arrays (radix.hpp). l1
// counts the blocks in the array that the pass gets. This is the whole array, or a block of a split
// transform.
struct Pass
{
  const Scalar* wa;  // the pass's twiddles
  int           ip;  // the radix
  int           l1, ido;
  int           flags;  // the flags (Setup::pass_flags) for arrays of this size
};

// All passes of a transform, in the order of the factors. In a split transform, the first passes
// are those of the split levels, one per level. All blocks of a level use the same pass. The passes
// of the leaf blocks follow.
struct Plan
{
  int  levels;  // the number of split levels, 0 if the transform is not split
  int  count;   // the number of passes
  Pass pass[Factors::max_count];

  const Pass* first() const { return pass; }

  const Pass* leaf() const { return pass + levels; }  // the first pass of the leaf blocks

  const Pass* end() const { return pass + count; }

  // Only length 1 has no pass. Then there is no last pass, and no pass that knows the length.
  const Pass* last() const
  {
    assert(count > 0);
    return pass + count - 1;
  }

  // the number of elements of the transform
  int length() const
  {
    assert(count > 0);
    return pass->ip * pass->ido;
  }
};

// The drivers, and the functions that call the kernel of one pass
template <class L> struct Passes
{
  using Vec = Vec_t<L>;

  // The steps of a transform read one of two arrays, x and y, and write the other. p is one of
  // them, and this function returns the other one.
  static ALWAYS_INLINE(Vec*) other(const Vec* p, Vec* x, Vec* y)
  {
    assert(p == x || p == y);
    return p == x ? y : x;
  }

  // The arrays of a run of passes. A pass reads `in` and writes `out`. Then swap() makes this
  // output the input of the next pass, which writes the other one of the two work arrays.
  struct PassArrays
  {
    const Vec* in;
    Vec*       out;
    Vec *      work1, *work2;

    // The first pass writes work2, or work1 if the input is in work2.
    ALWAYS_INLINE() PassArrays(const Vec* input, Vec* w1, Vec* w2)
    : in(input), out(input == w2 ? w1 : w2), work1(w1), work2(w2)
    {
      assert(work1 != work2);
    }

    // Not `in = out`: with that, Clang's drivers for 64-bit Arm execute a few instructions more.
    ALWAYS_INLINE(void) swap()
    {
      if (out == work2) {
        out = work1;
        in  = work2;
      } else {
        out = work2;
        in  = work1;
      }
    }

    // The output of the last pass, to be called after swap(). `in` is then one of the work arrays
    // and not the input of the transform, so the cast may remove const.
    // Without the cast, as in `in == work1 ? work1 : work2`, the compilers make other code.
    ALWAYS_INLINE(Vec*) result() const
    {
      assert(in == work1 || in == work2);
      return const_cast<Vec*>(in);
    }
  };

  // One pass of a real transform. flags: the flags of the pass. They are an argument, because the
  // first pass of a backward transform has others than the plan (first_pass_flags()).
  template <Direction D>
  static ALWAYS_INLINE(void) rfft_pass_ps(Pass pass, const Vec* in, Vec* out, int flags)
  {
    RealPassRadices<L>::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      RealPass<L, P>::template call<D>(flags, pass.ido, pass.l1, in, out, pass.wa);
    });
  }

  // one pass of the complex transforms
  static ALWAYS_INLINE(void) cfft_pass_ps(Pass pass, const Vec* in, Vec* out, Direction direction)
  {
    // The vectors per row. If each call computes them, Clang and GCC make the drivers longer. The
    // variable must not be const: GCC 7 stops with an internal error if it is.
    int row = 2 * pass.ido;
    CplxPassRadices<L>::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      CplxPass<L, P>::call(pass.flags, row, pass.l1, in, out, pass.wa, direction);
    });
  }

  // The drivers run the passes first .. end-1 of a plan. These are all passes of a transform that
  // is not split, or those of a leaf block of a split transform. There is at least one.
  //
  // In a composed real split, the sweep over the leaf blocks does their last pass in the plan, the
  // one with ido == 1 (split_real_dein_composed, split_real_inter_composed). Then the range ends
  // before that pass.

  // the passes of the real forward transform, last to first
  static NEVER_INLINE(Vec*) rfftf1_ps(const Pass* first, const Pass* end, const Vec* input,
                                      Vec* work1, Vec* work2)
  {
    assert(first != end);
    PassArrays arrays(input, work1, work2);
    for (const Pass* pass = end; pass != first;) {
      --pass;
      rfft_pass_ps<PFFFT_FORWARD>(*pass, arrays.in, arrays.out, pass->flags);
      arrays.swap();
    }
    return arrays.result();
  }

  // the passes of the real backward transform
  static NEVER_INLINE(Vec*) rfftb1_ps(const Pass* first, const Pass* end, const Vec* input,
                                      Vec* work1, Vec* work2)
  {
    assert(first != end);
    PassArrays  arrays(input, work1, work2);
    const Pass* pass = first;
    if constexpr (L::prefetch) {
      // The first pass has a call of its own, because its flags differ. With one loop that picks
      // the flags per pass, short real transforms are slower with Clang (docs/tuning.md). Without
      // L::prefetch both sets of flags choose the same kernel.
      rfft_pass_ps<PFFFT_BACKWARD>(*pass, arrays.in, arrays.out, first_pass_flags(pass->flags));
      arrays.swap();
      ++pass;
    }
    for (; pass != end; ++pass) {
      rfft_pass_ps<PFFFT_BACKWARD>(*pass, arrays.in, arrays.out, pass->flags);
      arrays.swap();
    }
    return arrays.result();
  }

  // passes of a complex transform, from arrays.in on
  static ALWAYS_INLINE(void) cfft_passes(const Pass* first, const Pass* end, PassArrays& arrays,
                                         Direction direction)
  {
    for (const Pass* pass = first; pass != end; ++pass) {
      cfft_pass_ps(*pass, arrays.in, arrays.out, direction);
      arrays.swap();
    }
  }

  // the passes of a complex transform
  static NEVER_INLINE(Vec*) cfftf1_ps(const Pass* first, const Pass* end, const Vec* input,
                                      Vec* work1, Vec* work2, Direction direction)
  {
    assert(first != end);
    PassArrays arrays(input, work1, work2);
    cfft_passes(first, end, arrays, direction);
    return arrays.result();
  }

  // The passes of the forward complex transform, from its interleaved input. The first pass
  // uninterleaves the input while it reads it, as in split_top_ps, so this needs no sweep of its
  // own. The passes write x and y in turn, x first. The input can be one of the two: the first pass
  // works in place, and the second pass writes y after the first one has read all of the input.
  static NEVER_INLINE(Vec*) cfftf_interleaved_ps(const Pass* first, const Pass* end,
                                                 const Vec* input, Vec* x, Vec* y)
  {
    assert(first->l1 == 1 && SplitTop<L>::fused(first->ip, first->ido));
    // This function needs only one mode, so it does not call split_top_ps, which can run all.
    SplitTop<L>::template call_mode<SplitTopMode::uninterleave>(
        first->ip, first->ido, input, x, first->wa, nullptr, nullptr, 0, first->flags);
    PassArrays arrays(x, x, y);
    cfft_passes(first + 1, end, arrays, PFFFT_FORWARD);
    return arrays.result();
  }

  // The passes of the backward complex transform. The last pass writes its output interleaved, so
  // this needs no INTERLEAVE2 sweep over the result.
  static NEVER_INLINE(Vec*) cfftb_interleaved_ps(const Pass* first, const Pass* end,
                                                 const Vec* input, Vec* work1, Vec* work2)
  {
    PassArrays  arrays(input, work1, work2);
    const Pass* last = end - 1;
    cfft_passes(first, last, arrays, PFFFT_BACKWARD);
    // factorize_complex puts 8, 6 or 4 last
    RadixList<8, 6, 4>::dispatch(last->ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      CplxPass<L, P>::backward_interleaved(last->flags, last->l1, arrays.in, arrays.out);
    });
    return arrays.out;
  }
};

}  // namespace

#endif  // PFFFT_FFT_PASSES_PASSES_HPP
