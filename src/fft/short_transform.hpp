// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The shortest transforms, each length and direction in a function of its own.
//
// In a short transform, much of the time goes into the calls of the kernels, into the start and the
// end of their loops, and into loads that wait for stores. Here the plan is a constant. The
// compiler inlines all steps, unrolls most loops, and keeps many vectors in registers between two
// steps. The steps and the kernels are those of the longer transforms, so the results have the same
// bits.
//
// Contract: A function reads all of its input before it writes the output, so it works in place. It
// has its two work arrays on the stack.

#ifndef PFFFT_FFT_SHORT_TRANSFORM_HPP
#define PFFFT_FFT_SHORT_TRANSFORM_HPP

#include "../pffft_config.h"
#include "../simd/pf_backend.h"
#include "direction.hpp"
#include "factors.hpp"
#include "layout.hpp"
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

// The plan of a transform as constants
template <class L, bool Real, int Length> struct ShortPlan
{
  static constexpr int elements     = Length / L::lanes;
  static constexpr int vec_per_elem = Real ? 1 : 2;
  static constexpr int vectors      = elements * vec_per_elem;  // of an array
  static constexpr int Ncvec        = vectors / 2;

  // radix6_max does not limit the radix 6 here. A setup with a lower limit has other factors, and
  // then matches() is false.
  static constexpr Factors factors =
      Real ? factorize_real<L>(elements, size_t(-1)) : factorize_complex<L>(elements);
  static constexpr int count = factors.count;

  // A pass. twiddles: where they start, in scalars after the first twiddle of the setup.
  struct ConstPass
  {
    int ip, l1, ido, twiddles;
  };

  static constexpr ConstPass pass(int number)
  {
    ConstPass result{};
    int       k = 0, twiddles = vectors * (L::lanes - 1);  // as Setup::pass_part()
    factors.for_each_pass([&](int ip, int l1, int ido) {
      if (k++ == number) result = {ip, l1, ido, twiddles};
      twiddles += (ip - 1) * ido * vec_per_elem;
    });
    return result;
  }

  // whether the plan of a setup has the same passes
  static bool matches(const Plan& plan)
  {
    if (plan.levels || plan.count != count) return false;
    for (int k = 0; k < count; ++k)
      if (plan.pass[k].ip != factors.radix[k]) return false;
    return true;
  }
};

// The functions of a layout
template <class L> struct ShortTransform
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Scalar = Scalar_t<L>;
  using Steps  = CplxSteps<L, true>;

  // Returns p, but the compiler does not know that the result is p. In
  //   if (ordered) f(p); else g(p);
  // GCC does the loads that f and g have in common before the test, and has to save up to 28
  // vectors on the stack. In f(hidden(p)) it sees no common loads.
  static ALWAYS_INLINE(const Vec*) hidden(const Vec* p)
  {
    __asm__("" : "+r"(p));
    return p;
  }

  // The kernels of pass K without flags. They are inline.
  template <class P, int K>
  static ALWAYS_INLINE(void) real_forward(const Vec* e, const Vec* in, Vec* out)
  {
    constexpr auto pass = P::pass(K);
    using Kernel        = RealPass<L, pass.ip>;
    const Scalar* wa    = as_scalars(e) + pass.twiddles;
    if constexpr (pass.ip == 4)
      Kernel::bodyf(pass.ido, pass.l1, in, out, wa, wa + pass.ido, wa + 2 * pass.ido, 0);
    else Kernel::bodyf(pass.l1, in, out);  // 6 and 8
  }

  template <class P, int K>
  static ALWAYS_INLINE(void) real_backward(const Vec* e, const Vec* in, Vec* out)
  {
    constexpr auto pass = P::pass(K);
    using Kernel        = RealPass<L, pass.ip>;
    const Scalar* wa    = as_scalars(e) + pass.twiddles;
    if constexpr (pass.ip == 4)
      Kernel::bodyb(pass.ido, pass.l1, in, out, wa, wa + pass.ido, wa + 2 * pass.ido, 0);
    else Kernel::template bodyb<0>(pass.l1, in, out);  // 6 and 8
  }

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
    else Kernel::template body<0, D, false>(pass.l1, in, out);  // 6 and 8
  }

  // the last backward pass, with its output interleaved
  template <class P, int K> static ALWAYS_INLINE(void) cplx_last_interleaved(const Vec* in,
                                                                             Vec*       out)
  {
    constexpr auto pass = P::pass(K);
    using Kernel        = CplxPass<L, pass.ip>;
    if constexpr (pass.ip == 4) Kernel::template body_interleaved<0>(pass.l1, in, out);
    else Kernel::template body<0, PFFFT_BACKWARD, true>(pass.l1, in, out);  // 6 and 8
  }

  // Makes the compiler store the whole array, also if it has the vectors in registers for the next
  // step. Only GCC for RISC-V needs this. It may fuse any product with any sum (-ffp-contract=fast,
  // see CMakeLists.txt). It would fuse a product at the end of a step with a sum of the next step,
  // which the general code cannot do. A product that is also stored stays a product.
  template <int Vectors> static ALWAYS_INLINE(void) keep_stores([[maybe_unused]] const Vec* array)
  {
#  if defined(__riscv) && !defined(__clang__)
    __asm__("" : : "m"(*reinterpret_cast<const Vec(*)[Vectors]>(array)));
#  endif
  }

  // Runs the passes of the plan P: run(k, in, out) for k = K, K + 1, ... They write a and b in
  // turn, and the last one writes `last`.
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

  // The transforms. A function for each direction: in one function for both, GCC loads all twiddles
  // before the test of the direction, and saves them on the stack.
  //
  // alignas: some vector types, such as those of AVX, are aligned less than their registers.
  // Without it, loads and stores would cross cache lines. On RISC-V, stack_align is only the
  // alignment of a lane. Arrays aligned to 64 bytes were up to 5% slower there (GCC 14, SpacemiT
  // X60).
  template <bool Real, int Length>
  static NEVER_INLINE(void) short_forward(const Vec* e, const Scalar* input, Scalar* output,
                                          bool ordered)
  {
    using P                             = ShortPlan<L, Real, Length>;
    constexpr int                 Ncvec = P::Ncvec;
    const Vec*                    in    = as_vectors<L>(input);
    Vec*                          out   = as_vectors<L>(output);
    alignas(Ops::stack_align) Vec a[P::vectors];
    alignas(Ops::stack_align) Vec b[P::vectors];
    Vec*                          passed = P::count % 2 ? a : b;

    assert(VALIGNED(input) && VALIGNED(output));
    if constexpr (Real) {
      run_passes<P>(in, a, b, passed, [&](auto k, const Vec* x, Vec* y) ALWAYS_INLINE_LAMBDA {
        real_forward<P, P::count - 1 - k>(e, x, y);
      });
      if (ordered) RealSteps<L>::real_finalize_reorder_body(Ncvec, passed, out, hidden(e), false);
      else {
        assume(passed != out);  // so the step has no code for the case in place
        RealSteps<L>::real_finalize_body(Ncvec, passed, out, e);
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
      if (ordered) RealSteps<L>::real_reorder_preprocess_body(Ncvec, hidden(in), b, hidden(e));
      else RealSteps<L>::real_preprocess_body(Ncvec, in, b, e);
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

  // The functions for a setup with this plan, if one of the lengths N has it. Else the pointers are
  // null.
  template <bool Real, int... N>
  static ShortFunctions<L> find(Lengths<N...>, [[maybe_unused]] const Plan& plan)
  {
    ShortFunctions<L> found = {nullptr, nullptr};
    (void) (... || take<Real, N>(plan, found));
    return found;
  }

private:
  template <bool Real, int N>
  static ALWAYS_INLINE(bool) take([[maybe_unused]] const Plan&        plan,
                                  [[maybe_unused]] ShortFunctions<L>& found)
  {
    // the layout whose setups take this length, see make_setup() in api.hpp
    using Taker = SimdLayout<!Real && N % (8 * 8) == 0 ? most_lanes : main_lanes>;
    if constexpr (std::is_same_v<L, Taker>) {
      if (ShortPlan<L, Real, N>::matches(plan)) {
        found = {short_forward<Real, N>, short_backward<Real, N>};
        return true;
      }
    }
    return false;
  }
};

template <class L> ShortFunctions<L> find_short_functions(const Plan&                    plan,
                                                          const typename Setup<L>::Kind& kind)
{
  const size_t bytes = size_t(plan.length()) * kind.vec_per_elem * sizeof(Vec_t<L>);
  // half of prefetch_min: from there on, the first pass prefetches (Setup::pass_flags)
  if (bytes >= kind.thresholds.prefetch_min / 2 || bytes >= kind.thresholds.whole_lines_min)
    return {};
  using Short = ShortTransform<L>;
  if (kind.real) return Short::template find<true>(ShortReal{}, plan);
  return Short::template find<false>(ShortComplex{}, plan);
}

#endif  // PF_SHORT_TRANSFORMS

// The transform with the functions of the setup. False if the setup has none: then nothing
// happened.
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
