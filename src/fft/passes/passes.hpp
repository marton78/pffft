// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The plan of a transform, which is the list of its passes, and `Passes`, the functions that
run the passes one after the other.

When a program makes a setup, `Setup::pass_plan()` (`setup.hpp`) fills a `Plan`: one `Pass` for each
factor of the length, with the arguments that the pass needs. When a transform runs, a driver goes
through a range of the plan and calls the kernel of each pass (`radix_*.hpp`).

The drivers here do not know about the steps before and after the passes, such as finalize and
preprocess. `transform.hpp` runs these steps and calls the drivers. In a split transform,
`split.hpp` calls them, once for each leaf block. Only two drivers do a part of another step too, to
save a sweep over the array: `cfftf_interleaved_ps()` takes the interleaved input of a forward
transform, and `cfftb_interleaved_ps()` stores the output of a backward one interleaved.

**The arrays.** The kernels cannot work in place. So the passes write two arrays in turn: the first
pass writes one of them, the second pass reads this one and writes the other, and so on. The caller
gives both arrays, which are usually the output of the transform and its work array. The driver
returns the one that has the result. The input of the driver can be a third array or one of the two.
`PassArrays` keeps track of the arrays.

**Order.** The plan lists the passes in the order of the factors. The complex transforms and the
backward real transform run them in this order, the forward real transform from the last to the
first. See `factors.hpp` for the order of the factors, and docs/glossary.md for the terms.
*/

#ifndef PFFFT_FFT_PASSES_PASSES_HPP
#define PFFFT_FFT_PASSES_PASSES_HPP

#include "../../pffft_config.h"
#include "../direction.hpp"
#include "../factors.hpp"
#include "../layout.hpp"
#include "../named_radices.hpp"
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

/// One pass of a transform: the arguments of its kernel, apart from the arrays and the direction.
/// `CplxPass` (`radix.hpp`) describes them.
struct Pass
{
  /// The twiddles of the pass.
  const Scalar* wa;

  /// The radix.
  int ip;

  /// `l1` is the number of blocks in the array that the pass gets. This is the array of the whole
  /// transform, or in a split transform a block of it. `ido` is the number of elements in a row. In
  /// a complex transform, an element is two vectors, so `cfft_pass_ps()` gives 2*`ido` to the
  /// kernels.
  int l1, ido;

  /// The flags for an array of this size (`Setup::pass_flags()`).
  int flags;
};

/// All passes of a transform, in the order of the factors.
///
/// In a split transform, the first passes are those of the split levels, one for each level. All
/// blocks of a level use the same pass. The passes of the leaf blocks follow. All leaf blocks use
/// the same passes.
struct Plan
{
  int  levels;                    // the number of split levels, 0 if the transform is not split
  int  count;                     // the number of passes
  Pass pass[Factors::max_count];  // the first `count` of them are used

  /// The first pass.
  /// @returns a pointer to it
  const Pass* first() const { return pass; }

  /// The first pass of the leaf blocks. If the transform is not split, this is the first pass.
  /// @returns a pointer to it
  const Pass* leaf() const { return pass + levels; }

  /// The end of the list.
  /// @returns a pointer behind the last pass
  const Pass* end() const { return pass + count; }

  /// The last pass. A transform of length 1 has no pass, and must not call this function.
  /// @returns a pointer to it
  const Pass* last() const
  {
    assert(count > 0);
    return pass + count - 1;
  }

  /// The product of the radices of all passes. This is the length of the transform, divided by the
  /// number of lanes. The function computes it from the first pass, so it must not be called for a
  /// transform of length 1, which has no pass.
  /// @returns the number of elements in the array of the transform
  int length() const
  {
    assert(count > 0);
    return pass->ip * pass->ido;
  }
};

/// The drivers, and the functions that call the kernel of one pass.
/// @tparam L  the layout
template <class L> struct Passes
{
  using Vec = Vec_t<L>;

  /// Returns the other one of two arrays. The steps of a transform read one of two arrays and write
  /// the other, so the code often has to change from one to the other.
  /// @param p     `x` or `y`
  /// @param x, y  the two arrays
  /// @returns `y` if `p` is `x`, else `x`
  static ALWAYS_INLINE(Vec*) other(const Vec* p, Vec* x, Vec* y)
  {
    assert(p == x || p == y);
    return p == x ? y : x;
  }

  /**
  The arrays of the next pass, while a driver runs.

  A driver calls the pass with `in` and `out`, and then `swap()`. This makes the output of the pass
  the input of the next one, and the other work array its output:

                reads      writes
      pass 1    input      work2
      pass 2    work2      work1
      pass 3    work1      work2
  */
  struct PassArrays
  {
    const Vec* in;             // what the next pass reads
    Vec*       out;            // what the next pass writes
    Vec *      work1, *work2;  // the two arrays that the passes write in turn

    /// Sets the arrays of the first pass. It writes `w2`, or `w1` if the input is in `w2`.
    /// @param input   the input of the first pass: a third array, `w1` or `w2`
    /// @param w1, w2  the two arrays that the passes write in turn
    ALWAYS_INLINE() PassArrays(const Vec* input, Vec* w1, Vec* w2)
    : in(input), out(input == w2 ? w1 : w2), work1(w1), work2(w2)
    {
      assert(work1 != work2);
    }

    /// Goes on to the next pass: its input is the output of the pass before.
    ///
    /// The function compares `out` with `work2` and then sets `in` to a work array. With `in = out`
    /// instead, the drivers that Clang makes for 64-bit Arm execute a few instructions more.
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

    /**
    The output of the last pass. The driver calls this function after the last `swap()`.

    After `swap()`, `in` is one of the work arrays and not the input of the transform. So the cast
    may remove `const`. Without the cast, as in `in == work1 ? work1 : work2`, the compilers make
    other code.

    @returns the array with the result, `work1` or `work2`
    */
    ALWAYS_INLINE(Vec*) result() const
    {
      assert(in == work1 || in == work2);
      return const_cast<Vec*>(in);
    }
  };

  /// Runs one pass of a real transform.
  /// @tparam D          forward or backward
  /// @param pass        the pass
  /// @param in, out     its input and its output, which must not overlap
  /// @param flags       the flags of the pass. They are an argument, because the first pass of a
  ///                    backward transform has other flags than the plan (`first_pass_flags()`).
  template <Direction D>
  static ALWAYS_INLINE(void) rfft_pass_ps(Pass pass, const Vec* in, Vec* out, int flags)
  {
    RealPassRadices<L>::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      if constexpr (NamedRadices<L>.has_real(P))
        RealPass<L, P>::template call<D>(flags, pass.ido, pass.l1, in, out, pass.wa);
    });
  }

  /// Runs one pass of a complex transform.
  /// @param pass       the pass
  /// @param in, out    its input and its output, which must not overlap
  /// @param sign       the sign of the transform, from `sign_of()`
  static ALWAYS_INLINE(void) cfft_pass_ps(Pass pass, const Vec* in, Vec* out, int sign)
  {
    // The number of vectors in a row. If each call below computes this number, Clang and GCC make
    // the drivers longer. The variable must not be const: GCC 7 stops with an internal error then.
    int row = 2 * pass.ido;
    CplxPassRadices<L>::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      if constexpr (NamedRadices<L>.has_complex(P))
        CplxPass<L, P>::call(pass.flags, row, pass.l1, in, out, pass.wa, sign);
    });
  }

  /**
  Runs passes of a forward real transform, from the last one to the first one.

  All drivers here run the passes `first` to `end - 1` of a plan. In most cases these are all passes
  of a transform, or all passes of a leaf block of a split transform. The range is shorter if
  another function does a pass:
  - The first pass of a backward complex transform can run in place
    (`SplitTop::first_backward_pass_in_place()`). Then the range starts with the second pass.
  - In a composed real transform, the sweep over the leaf blocks also does the last pass of the
    plan, which has `ido` = 1 (`split_real_dein_composed()` and `split_real_inter_composed()` in
    `split.hpp`). Then the range ends before this pass.

  There must be at least one pass in the range.

  @param first         the first pass of the range
  @param end           the end of the range, one pass behind the last one
  @param input         the input: a third array or one of the work arrays
  @param work1, work2  the two arrays that the passes write in turn
  @returns the array with the result, `work1` or `work2`
  */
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

  /// Runs passes of a backward real transform, from the first one to the last one. See
  /// `rfftf1_ps()` for the range of the passes.
  /// @param first         the first pass of the range
  /// @param end           the end of the range, one pass behind the last one
  /// @param input         the input: a third array or one of the work arrays
  /// @param work1, work2  the two arrays that the passes write in turn
  /// @returns the array with the result, `work1` or `work2`
  static NEVER_INLINE(Vec*) rfftb1_ps(const Pass* first, const Pass* end, const Vec* input,
                                      Vec* work1, Vec* work2)
  {
    assert(first != end);
    PassArrays  arrays(input, work1, work2);
    const Pass* pass = first;
    if constexpr (L::prefetch) {
      // The first pass has a call of its own, because its flags differ (first_pass_flags()). If a
      // single loop chose the flags for each pass, short real transforms would be slower with Clang
      // (docs/tuning.md). Without L::prefetch, both sets of flags choose the same kernel, so the
      // loop below runs this pass too.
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

  /// Runs passes of a complex transform, from the first one to the last one.
  /// @param first      the first pass of the range
  /// @param end        the end of the range, one pass behind the last one. The range can be empty.
  /// @param arrays     the arrays of the first pass. After the call, `arrays.in` is the output of
  ///                   the last pass.
  /// @param sign       the sign of the transform, from `sign_of()`
  static ALWAYS_INLINE(void) cfft_passes(const Pass* first, const Pass* end, PassArrays& arrays,
                                         int sign)
  {
    for (const Pass* pass = first; pass != end; ++pass) {
      cfft_pass_ps(*pass, arrays.in, arrays.out, sign);
      arrays.swap();
    }
  }

  /// Runs passes of a complex transform, forward or backward. See `rfftf1_ps()` for the range of
  /// the passes.
  /// @param first         the first pass of the range
  /// @param end           the end of the range, one pass behind the last one
  /// @param input         the input: a third array or one of the work arrays
  /// @param work1, work2  the two arrays that the passes write in turn
  /// @param sign          the sign of the transform, from `sign_of()`. With the direction instead,
  ///                      GCC and Clang make this driver longer.
  /// @returns the array with the result, `work1` or `work2`
  static NEVER_INLINE(Vec*) cfftf1_ps(const Pass* first, const Pass* end, const Vec* input,
                                      Vec* work1, Vec* work2, int sign)
  {
    assert(first != end);
    PassArrays arrays(input, work1, work2);
    cfft_passes(first, end, arrays, sign);
    return arrays.result();
  }

  /**
  Runs all passes of a forward complex transform whose input is interleaved.

  The first pass separates the real and the imaginary parts while it reads them, so this needs no
  sweep of its own. `SplitTop` has this pass, which it also uses for split transforms
  (`split_top.hpp`). `SplitTop::fused()` says whether it can do the first pass of a plan. If it
  cannot, this driver must not be called.

  The passes write `x` and `y` in turn, `x` first. The input can be `x` or `y`: the first pass can
  work in place here, and the second pass writes `y` only after the first one has read all of the
  input.

  @param first  the first pass of the plan
  @param end    the end of the plan
  @param input  the interleaved input: a third array, `x` or `y`
  @param x, y   the two arrays that the passes write in turn
  @returns the array with the result, `x` or `y`
  */
  static NEVER_INLINE(Vec*) cfftf_interleaved_ps(const Pass* first, const Pass* end,
                                                 const Vec* input, Vec* x, Vec* y)
  {
    assert(first->l1 == 1 && SplitTop<L>::fused(first->ip, first->ido));
    // Not Split::split_top_ps(): that function has the code for all modes, and one is enough here.
    SplitTop<L>::template call_mode<SplitTopMode::uninterleave>(
        first->ip, first->ido, input, x, first->wa, nullptr, nullptr, 0, first->flags);
    PassArrays arrays(x, x, y);
    cfft_passes(first + 1, end, arrays, sign_of(PFFFT_FORWARD));
    return arrays.result();
  }

  /**
  Runs passes of a backward complex transform. The last pass stores its output interleaved, so this
  needs no sweep of its own.

  @param first         the first pass of the range
  @param end           the end of the plan. The last pass must have radix 8, 6 or 4.
  @param input         the input, not interleaved: a third array or one of the work arrays
  @param work1, work2  the two arrays that the passes write in turn
  @returns the array with the interleaved result, `work1` or `work2`
  */
  static NEVER_INLINE(Vec*) cfftb_interleaved_ps(const Pass* first, const Pass* end,
                                                 const Vec* input, Vec* work1, Vec* work2)
  {
    PassArrays  arrays(input, work1, work2);
    const Pass* last = end - 1;
    cfft_passes(first, last, arrays, sign_of(PFFFT_BACKWARD));
    // With four or eight lanes, factorize_complex() always puts an 8, a 6 or a 4 last.
    RadixList<8, 6, 4>::dispatch(last->ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      if constexpr (NamedRadices<L>.has_complex(P))
        CplxPass<L, P>::backward_interleaved(last->flags, last->l1, arrays.in, arrays.out);
    });
    return arrays.out;
  }
};

}  // namespace

#endif  // PFFFT_FFT_PASSES_PASSES_HPP
