// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `ShortTransform`: the shortest transforms, each length and direction in a function of its
own.

**Why.** A short transform spends much of its time around the arithmetic: in the calls of the
kernels, at the start and the end of their loops, and in loads that wait for stores. In the
functions here, the length is a constant. So the compiler inlines all steps, unrolls most loops, and
keeps many vectors in registers from one step to the next. docs/tuning.md ("The shortest
transforms") says how much time this saves, and docs/glossary.md explains the terms.

**The results have the same bits as those of the general code.** The functions contain no arithmetic
of their own. They call the functions `body...()` of the passes and of the steps, which the general
code uses too.

**How they are found.** The table in `short_lengths.hpp` has the lengths for each target. When a
program makes a setup, `find_short_functions()` compares the plan of the setup with the plan that
the functions of this length have (`ShortPlan`). If they are the same, the setup gets pointers to
the two functions. `run_short_transform()` calls them. Otherwise the general code in `transform.hpp`
runs the transform. This happens if the tuning leads to another plan, to prefetches or to whole-line
stores.

**The arrays.** A function reads all of its input before it writes the output, so the two can be the
same array. It has two arrays for intermediate results on the stack, and needs no work array.
*/

#ifndef PFFFT_FFT_SHORT_TRANSFORM_HPP
#define PFFFT_FFT_SHORT_TRANSFORM_HPP

#include "../pffft_config.h"
#include "../simd/pf_backend.h"
#include "direction.hpp"
#include "factors.hpp"
#include "layout.hpp"
#include "named_lengths.hpp"
#include "passes/pass_policy.hpp"
#include "passes/passes.hpp"
#include "passes/radix.hpp"
#include "passes/radix_complex_2_to_5.hpp"
#include "passes/radix_complex_8_6.hpp"
#include "passes/radix_real_2_3.hpp"
#include "passes/radix_real_4.hpp"
#include "passes/radix_real_5_8_6.hpp"
#include "setup.hpp"
#include "short_lengths.hpp"
#include "split_top.hpp"
#include "steps/steps_complex.hpp"
#include "steps/steps_real.hpp"
#include "steps/steps_real4.hpp"
#include "steps/steps_real8.hpp"
#include "transform.hpp"

#include <cassert>
#include <cstddef>
#include <type_traits>

namespace {

#if PF_SHORT_TRANSFORMS

/// The plan of a short transform, as constants.
/// @tparam L       the layout
/// @tparam Real    true for a real transform, false for a complex one
/// @tparam Length  the length of the transform
template <class L, bool Real, int Length> struct ShortPlan
{
  /// The number of elements in an array: the length in one lane.
  static constexpr int elements = Length / L::lanes;

  /// The number of vectors in an element.
  static constexpr int vec_per_elem = Real ? 1 : 2;

  /// The number of vectors in an array.
  static constexpr int vectors = elements * vec_per_elem;

  /// The number of complex vectors in an array.
  static constexpr int Ncvec = vectors / 2;

  /// The factors of the length. The threshold `radix6_max` does not limit the radix 6 here. If a
  /// setup has a lower limit, it can have other factors, and then `matches()` is false.
  static constexpr Factors factors =
      Real ? factorize_real<L>(elements, size_t(-1)) : factorize_complex<L>(elements);

  /// The number of passes.
  static constexpr int count = factors.count;

  /// A pass of the plan.
  struct ConstPass
  {
    /// The radix, `l1` and `ido`, and where the twiddles of the pass start: the number of scalars
    /// after the first twiddle of the setup.
    int ip, l1, ido, twiddles;
  };

  /// Finds a pass of the plan.
  /// @param number  the number of the pass, from 0 on, in the order of the factors
  /// @returns the pass
  static constexpr ConstPass pass(int number)
  {
    ConstPass result{};
    int       k = 0, twiddles = vectors * (L::lanes - 1);  // the same place as Setup::pass_part()
    factors.for_each_pass([&](int ip, int l1, int ido) {
      if (k++ == number) result = {ip, l1, ido, twiddles};
      twiddles += (ip - 1) * ido * vec_per_elem;
    });
    return result;
  }

  /// Says whether the plan of a setup has the same passes.
  /// @param plan  the plan of the setup
  /// @returns true if the functions for this length can run its transforms
  static bool matches(const Plan& plan)
  {
    if (plan.levels || plan.count != count) return false;
    for (int k = 0; k < count; ++k)
      if (plan.pass[k].ip != factors.radix[k]) return false;
    return true;
  }
};

/// The functions for the short transforms of one layout.
/// @tparam L  the layout
template <class L> struct ShortTransform
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Scalar = Scalar_t<L>;

  /// The steps around the passes of complex transforms, in the version for short transforms
  /// (`steps/steps_complex.hpp`).
  using Steps = CplxSteps<L, true>;

  /**
  Returns its argument, but the compiler does not know that the result is the same pointer.

  This is for code of the following form:

      if (ordered) f(p); else g(p);

  If f and g have loads in common, GCC does these loads before the test. Then it has up to 28
  vectors at a time, and must save them on the stack. In `f(hidden(p))`, GCC does not see that the
  loads are the same.

  @param p  the pointer
  @returns the same pointer
  */
  static ALWAYS_INLINE(const Vec*) hidden(const Vec* p)
  {
    __asm__("" : "+r"(p));
    return p;
  }

  /// Runs a pass of a forward real transform, inlined and without flags.
  /// @tparam P   the plan, a `ShortPlan`
  /// @tparam K   the number of the pass
  /// @param e    the twiddles of the setup
  /// @param in   the input of the pass
  /// @param out  the output of the pass, another array
  template <class P, int K>
  static ALWAYS_INLINE(void) real_forward(const Vec* e, const Vec* in, Vec* out)
  {
    constexpr auto pass = P::pass(K);
    using Kernel        = RealPass<L, pass.ip>;
    const Scalar* wa    = as_scalars(e) + pass.twiddles;
    if constexpr (pass.ip == 4)
      Kernel::bodyf(pass.ido, pass.l1, in, out, wa, wa + pass.ido, wa + 2 * pass.ido, 0);
    else Kernel::bodyf(pass.l1, in, out);  // radix 6 or 8, without twiddles
  }

  /// Runs a pass of a backward real transform, inlined and without flags.
  /// @tparam P   the plan, a `ShortPlan`
  /// @tparam K   the number of the pass
  /// @param e    the twiddles of the setup
  /// @param in   the input of the pass
  /// @param out  the output of the pass, another array
  template <class P, int K>
  static ALWAYS_INLINE(void) real_backward(const Vec* e, const Vec* in, Vec* out)
  {
    constexpr auto pass = P::pass(K);
    using Kernel        = RealPass<L, pass.ip>;
    const Scalar* wa    = as_scalars(e) + pass.twiddles;
    if constexpr (pass.ip == 4)
      Kernel::bodyb(pass.ido, pass.l1, in, out, wa, wa + pass.ido, wa + 2 * pass.ido, 0);
    else Kernel::template bodyb<0>(pass.l1, in, out);  // radix 6 or 8, without twiddles
  }

  /// Runs a pass of a complex transform, inlined and without flags.
  /// @tparam P          the plan, a `ShortPlan`
  /// @tparam K          the number of the pass
  /// @tparam D          forward or backward
  /// @param e           the twiddles of the setup
  /// @param in          the input of the pass
  /// @param out         the output of the pass, another array
  template <class P, int K, Direction D>
  static ALWAYS_INLINE(void) cplx(const Vec* e, const Vec* in, Vec* out)
  {
    constexpr auto pass = P::pass(K);
    constexpr int  row  = 2 * pass.ido;
    using Kernel        = CplxPass<L, pass.ip>;
    const Scalar* wa    = as_scalars(e) + pass.twiddles;
    if constexpr (pass.ip == 3) Kernel::template body<0, D>(row, pass.l1, in, out, wa, wa + row);
    else if constexpr (pass.ip == 4)
      Kernel::template body<0, D>(row, pass.l1, in, out, wa, wa + row, wa + 2 * row);
    else Kernel::template body<0, D, false>(pass.l1, in, out);  // radix 6 or 8
  }

  /// Runs the last pass of a backward complex transform, which writes its output interleaved.
  /// @tparam P   the plan, a `ShortPlan`
  /// @tparam K   the number of the pass
  /// @param in   the input of the pass
  /// @param out  the output of the pass, another array
  template <class P, int K> static ALWAYS_INLINE(void) cplx_last_interleaved(const Vec* in,
                                                                             Vec*       out)
  {
    constexpr auto pass = P::pass(K);
    using Kernel        = CplxPass<L, pass.ip>;
    if constexpr (pass.ip == 4) Kernel::template body_interleaved<0>(pass.l1, in, out);
    else Kernel::template body<0, PFFFT_BACKWARD, true>(pass.l1, in, out);  // radix 6 or 8
  }

  /**
  Makes the compiler store all vectors of an array, even if it still has them in registers for the
  next step.

  Only GCC for RISC-V needs this. There, the build allows GCC to fuse any product with any sum
  (`-ffp-contract=fast`, see `CMakeLists.txt`). So GCC would fuse a product at the end of one step
  with a sum of the next step, which is not possible in the general code. The results would then
  have other bits. A product that is also stored is not fused.

  @tparam Vectors  the number of vectors in the array
  @param array     the array
  */
  template <int Vectors> static ALWAYS_INLINE(void) keep_stores([[maybe_unused]] const Vec* array)
  {
#  if defined(__riscv) && !defined(__clang__)
    __asm__("" : : "m"(*reinterpret_cast<const Vec(*)[Vectors]>(array)));
#  endif
  }

  /**
  `hidden()` for GCC only.

  It is for the array between the last pass and finalize with eight lanes. The first step of
  finalize loads halves of vectors. If GCC knows the array, it takes the halves out of the registers
  that still have the vectors, and moves some of them through general-purpose registers. This is
  slower than a store and two loads. For Clang, `RealSteps::block_start()` does the same. With both,
  the code of Clang would be slower again. The function is there for the speed only: the results are
  right without it.

  @param p  the pointer
  @returns the same pointer
  */
  static ALWAYS_INLINE(const Vec*) hidden_from_gcc(const Vec* p)
  {
#  if defined(__clang__)
    return p;
#  else
    return hidden(p);
#  endif
  }

  /// Makes Clang align the stack of the function that calls this one. This is no instruction.
  ///
  /// Clang can keep all vectors of the two arrays in registers. Then there are no arrays in memory,
  /// and their `alignas` does not align the stack. But Clang also saves some registers on the
  /// stack, and every second one of them could cross a cache line. `PF_ALIGN_STACK` would align the
  /// stack too, but it would also change the code of the other lengths.
  static ALWAYS_INLINE(void) align_stack()
  {
#  if defined(__clang__) && defined(__AVX__)
    alignas(Ops::stack_align) Scalar place;
    __asm__("" : "=m"(place));
#  endif
  }

  /**
  Runs the passes number K, K + 1 and so on, up to the last one. The passes write `a` and `b` in
  turn, and the last one writes `last`.

  @tparam P    the plan, a `ShortPlan`
  @tparam K    the number of the first of these passes
  @tparam Run  the type of `run`
  @param in    the input of pass K
  @param a     the output of pass K, if it is not the last one
  @param b     the output of pass K + 1, if it is not the last one
  @param last  the output of the last pass
  @param run   the function that runs a pass. It is called as `run(k, x, y)`: `k` is the number of
               the pass as a type (`std::integral_constant`), `x` the input and `y` the output.
  */
  template <class P, int K = 0, class Run>
  static ALWAYS_INLINE(void) run_passes(const Vec* in, Vec* a, [[maybe_unused]] Vec* b, Vec* last,
                                        const Run& run)
  {
    const std::integral_constant<int, K> k;
    Vec*                                 out = K == P::count - 1 ? last : a;
    run(k, in, out);
    keep_stores<P::vectors>(out);
    if constexpr (K < P::count - 1) run_passes<P, K + 1>(a, b, a, last, run);
  }

  /**
  Runs a forward transform.

  There is a function for each direction. In one function for both, GCC would load all twiddles
  before the test of the direction, and save them on the stack.

  @tparam Real    true for a real transform, false for a complex one
  @tparam Length  the length of the transform
  @param e        the twiddles of the setup
  @param input    the signal
  @param output   the spectrum. It can be the same array as `input`.
  @param ordered  true if the spectrum gets the canonical order
  */
  template <bool Real, int Length>
  static NEVER_INLINE(void) short_forward(const Vec* e, const Scalar* input, Scalar* output,
                                          bool ordered)
  {
    using P             = ShortPlan<L, Real, Length>;
    constexpr int Ncvec = P::Ncvec;
    const Vec*    in    = as_vectors<L>(input);
    Vec*          out   = as_vectors<L>(output);
    // Some vector types, such as those of AVX, are aligned less than their registers. Without
    // alignas, loads and stores would cross the border between two cache lines. On RISC-V,
    // stack_align is only the alignment of a single lane. Arrays aligned to 64 bytes were up to 5%
    // slower there (GCC 14, SpacemiT X60).
    alignas(Ops::stack_align) Vec a[P::vectors];
    alignas(Ops::stack_align) Vec b[P::vectors];
    Vec*                          passed = P::count % 2 ? a : b;

    assert(VALIGNED(input) && VALIGNED(output));
    if constexpr (Real) {
      // the forward real transform runs the passes from the last one to the first one
      run_passes<P>(in, a, b, passed, [&](auto k, const Vec* x, Vec* y) ALWAYS_INLINE_LAMBDA {
        real_forward<P, P::count - 1 - k>(e, x, y);
      });
      const Vec* spectra = L::lanes == 8 ? hidden_from_gcc(passed) : passed;
      if (ordered) RealSteps<L>::real_finalize_reorder_body(Ncvec, spectra, out, hidden(e), false);
      else {
        assume(spectra != out);  // so real_finalize_body has no code for the case in place
        RealSteps<L>::real_finalize_body(Ncvec, spectra, out, e);
      }
    } else {
      constexpr auto first = P::pass(0);
      constexpr bool fused = SplitTop<L>::fused(first.ip, first.ido);
      if constexpr (!fused) {
        Transform<L>::uninterleave(Ncvec, in, b);
        in = b;
      }
      run_passes<P>(in, a, b, passed, [&](auto k, const Vec* x, Vec* y) ALWAYS_INLINE_LAMBDA {
        if constexpr (k == 0 && fused)
          SplitTop<L>::template body<PFFFT_FORWARD>(first.ip, SplitTopMode::uninterleave, first.ido,
                                                    x, y, as_scalars(e) + first.twiddles, nullptr,
                                                    nullptr, 0, 0);
        else cplx<P, k, PFFFT_FORWARD>(e, x, y);
      });
      if (ordered) Steps::cplx_finalize_reorder_body(Ncvec, passed, out, hidden(e), false);
      else Steps::cplx_finalize_body(Ncvec, passed, out, e);
    }
  }

  /// Runs a backward transform.
  /// @tparam Real    true for a real transform, false for a complex one
  /// @tparam Length  the length of the transform
  /// @param e        the twiddles of the setup
  /// @param input    the spectrum
  /// @param output   the signal. It can be the same array as `input`.
  /// @param ordered  true if the spectrum has the canonical order
  template <bool Real, int Length>
  static NEVER_INLINE(void) short_backward(const Vec* e, const Scalar* input, Scalar* output,
                                           bool ordered)
  {
    using P                             = ShortPlan<L, Real, Length>;
    constexpr int                 Ncvec = P::Ncvec;
    const Vec*                    in    = as_vectors<L>(input);
    Vec*                          out   = as_vectors<L>(output);
    alignas(Ops::stack_align) Vec a[P::vectors];
    alignas(Ops::stack_align) Vec b[P::vectors];

    assert(VALIGNED(input) && VALIGNED(output));
    if constexpr (Real) {
      if constexpr (L::lanes == 8) {
        align_stack();
        if (ordered)
          RealSteps<L>::template real_reorder_preprocess_body<true>(Ncvec, hidden(in), b,
                                                                    hidden(e));
        else RealSteps<L>::template real_preprocess_body<true>(Ncvec, in, b, e);
      } else {
        if (ordered) RealSteps<L>::real_reorder_preprocess_body(Ncvec, hidden(in), b, hidden(e));
        else RealSteps<L>::real_preprocess_body(Ncvec, in, b, e);
      }
      keep_stores<P::vectors>(b);
      run_passes<P>(b, a, b, out, [&](auto k, const Vec* x, Vec* y) ALWAYS_INLINE_LAMBDA {
        real_backward<P, k>(e, x, y);
      });
    } else {
      if (ordered) Steps::cplx_reorder_preprocess_body(Ncvec, hidden(in), b, hidden(e));
      else Steps::cplx_preprocess_body(Ncvec, in, b, e);
      keep_stores<P::vectors>(b);
      run_passes<P>(b, a, b, out, [&](auto k, const Vec* x, Vec* y) ALWAYS_INLINE_LAMBDA {
        if constexpr (k == P::count - 1) cplx_last_interleaved<P, k>(x, y);
        else cplx<P, k, PFFFT_BACKWARD>(e, x, y);
      });
    }
  }

  /// Finds the functions for a setup.
  ///
  /// The first argument is the list of lengths, a `Lengths` object.
  ///
  /// @tparam Real  true for real transforms, false for complex ones
  /// @tparam N     the lengths that have functions
  /// @param plan   the plan of the setup
  /// @returns the functions for the length with this plan, or null pointers if there is none
  template <bool Real, int... N>
  static ShortFunctions<L> find(Lengths<N...>, [[maybe_unused]] const Plan& plan)
  {
    ShortFunctions<L> found = {nullptr, nullptr};
    (void) (... || take<Real, N>(plan, found));
    return found;
  }

private:
  /// Takes the functions for one length if they suit the setup.
  /// @tparam Real  true for real transforms, false for complex ones
  /// @tparam N     the length
  /// @param plan   the plan of the setup
  /// @param found  gets the functions if they suit
  /// @returns true if they suit
  template <bool Real, int N>
  static ALWAYS_INLINE(bool) take([[maybe_unused]] const Plan&        plan,
                                  [[maybe_unused]] ShortFunctions<L>& found)
  {
    // Which layout can have a setup of this length? make_setup() in api.hpp says it. For complex
    // lengths that both can have, only the layout with the most lanes gets functions. Real lengths
    // have functions in both, for the CPUs without eight lanes and for a tuning that sets a limit.
    constexpr bool eight =
        most_lanes != main_lanes && (Real ? EightLayout::has_real && N % 128 == 0 : N % 64 == 0);
    constexpr bool named = has_length(N, Real) && L::can_get(N, Real);
    if constexpr (named && (L::lanes == main_lanes ? Real || !eight : eight)) {
      if (ShortPlan<L, Real, N>::matches(plan)) {
        found = {short_forward<Real, N>, short_backward<Real, N>};
        return true;
      }
    }
    return false;
  }
};

/// Finds the functions for a new setup, as `setup.hpp` describes it.
/// @tparam L    the layout
/// @param plan  the plan of the setup
/// @param kind  the kind of transform, with the thresholds
/// @returns the functions, or null pointers
template <class L> ShortFunctions<L> find_short_functions(const Plan&                    plan,
                                                          const typename Setup<L>::Kind& kind)
{
  const size_t bytes = size_t(plan.length()) * kind.vec_per_elem * sizeof(Vec_t<L>);
  // The functions have no prefetches and no whole-line stores. From half of prefetch_min on, the
  // first pass of a backward real transform would prefetch (Setup::pass_flags()).
  if (bytes >= kind.thresholds.prefetch_min / 2 || bytes >= kind.thresholds.whole_lines_min)
    return {};
  using Short = ShortTransform<L>;
  if (kind.real) return Short::template find<true>(ShortReal{}, plan);
  return Short::template find<false>(ShortComplex{}, plan);
}

#endif  // PF_SHORT_TRANSFORMS

/// Runs a transform by the functions of its setup, if the setup has them.
/// @tparam L         the layout
/// @param setup      the setup
/// @param input      the signal (forward) or the spectrum (backward)
/// @param output     the result. It can be the same array as `input`.
/// @param direction  forward or backward
/// @param ordered    true if the spectrum is in the canonical order
/// @returns false if the setup has no such functions. Then nothing has happened.
template <class L>
ALWAYS_INLINE(bool)
run_short_transform([[maybe_unused]] const Setup<L>*    setup,
                    [[maybe_unused]] const Scalar_t<L>* input, [[maybe_unused]] Scalar_t<L>* output,
                    [[maybe_unused]] Direction direction, [[maybe_unused]] bool ordered)
{
#if PF_SHORT_TRANSFORMS
  const ShortFunctions<L>& functions = setup->short_functions;
  if (functions.forward) {
    (direction == PFFFT_FORWARD ? functions.forward : functions.backward)(setup->e, input, output,
                                                                          ordered);
    return true;
  }
#endif
  return false;
}

}  // namespace

#endif  // PFFFT_FFT_SHORT_TRANSFORM_HPP
