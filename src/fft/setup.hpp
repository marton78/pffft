// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `Setup`: everything about a transform that does not depend on the data. This file also makes
a setup.

A program makes a setup once for a length and a kind of transform (real or complex), and then uses
it for many transforms. `make_setup()` in `api.hpp` chooses the layout and calls
`Setup::make_setup()`. docs/glossary.md explains the terms.

**What is in a setup:**
- the twiddles, in one block of memory;
- the plan (`plan`): the passes, each with its radix, its place in the FFT, its twiddles and its
  flags (`passes/passes.hpp`);
- the route (`route`): which functions run the transform, and in which array they start;
- on some targets, for the shortest lengths, two functions that run the whole transform
  (`short_functions`).

No transform changes the setup, so several threads can use one setup at the same time. With runtime
dispatch, `pffft_dispatch_variant.hpp` writes one more field, directly after the setup is made.

**How a setup is made.** `Setup::make_setup()` does these steps:
1. `kind_of()` takes the thresholds for this kind of transform from the tuning.
2. `factorize_real()` or `factorize_complex()` divides the length into factors (`factors.hpp`).
3. `pass_plan()` decides whether the transform is split and into how many levels
   (`Split::split_levels()`), and makes the plan. `pass_flags()` compares the size of the array that
   a pass gets with the thresholds.
4. `find_route()` chooses the route.
5. `find_short_functions()` looks for the functions of a short transform (`short_transform.hpp`).
6. `setup_twiddles()` computes the twiddles (`twiddles.hpp`).

**The twiddles in memory.** All arrays of a transform have S scalars: N for a real transform, 2N for
a complex one. The twiddles take as much memory as such an array:

    twiddles between the lanes, e        S - S/lanes scalars (none with one lane)
    twiddles of the first pass           (ip - 1) * ido * v scalars
    twiddles of the second pass          the same, with the ip and ido of this pass
    ...

Here v is the number of vectors in an element: 1 in a real transform, 2 in a complex one. A twiddle
of a pass applies to all lanes, so it is stored only once. That is why the passes need only v
scalars where the array of the transform has v vectors. The twiddles of all passes together are
S/lanes - v scalars, so the last v scalars of the memory are not used.
*/

#ifndef PFFFT_FFT_SETUP_HPP
#define PFFFT_FFT_SETUP_HPP

#include "../pffft_config.h"
#include "../pffft_names.h"
#include "../pffft_setup_head.h"  // IWYU pragma: keep (the fields of SETUP_STRUCT)
#include "aligned_memory.hpp"
#include "factors.hpp"
#include "layout.hpp"
#include "passes/pass_policy.hpp"
#include "passes/passes.hpp"
#include "pffft_types.h"
#include "short_lengths.hpp"
#include "split.hpp"
#include "split_top.hpp"
#include "twiddles.hpp"

#include <cassert>
#include <cstddef>
#include <cstdlib>

namespace {

/// Says which functions run a transform, and in which array they start. `split.hpp` explains split
/// and composed transforms, `transform.hpp` the functions and the arrays.
struct Route
{
  /// True if the transform is split, or if `transform_top_interleaved()` runs it. In a layout with
  /// four lanes, `transform_long()` is called for both. With eight lanes, it is called for the
  /// split ones only.
  bool long_path;

  /// Only for `transform_top_interleaved()`: true if the first pass of the forward transform can
  /// read the interleaved input (`Passes::cfftf_interleaved_ps()`).
  bool top_interleaved_fwd;

  /// Only for split transforms: true if one sweep moves the elements for all levels, false if there
  /// is a sweep for each level.
  bool composed;

  /// Only for composed transforms: whether an ordered real transform is composed in place too. An
  /// ordered real transform in place needs a copy at the end if its first step would have to write
  /// over the input (`transform.hpp`). This field is false if the composed transform needs this
  /// copy, and the one with a sweep per level does not. Then the transform has a sweep per level in
  /// place.
  bool compose_in_place;

  /// Whether the number of passes is odd: those of a leaf block if the transform is split, else
  /// those of the transform. Each pass writes the other array than the pass before. So this decides
  /// which array the first step has to write.
  bool odd_passes;

  /// Whether the composed transform ends in the other array than the one with a sweep per level, if
  /// both start in the same one. This depends on the number of levels.
  bool composed_flip;
};

#if PF_SHORT_TRANSFORMS
template <class L> struct Setup;

/// Finds the functions that run the whole transform, if it is one of the shortest
/// (`short_transform.hpp`). There are none if the tuning asks for prefetches or for whole-line
/// stores in arrays of this size, because these functions do neither.
/// @tparam L    the layout
/// @param plan  the plan of the transform
/// @param kind  the kind of transform, with the thresholds
/// @returns the functions, or null pointers
template <class L> ShortFunctions<L> find_short_functions(const Plan&                    plan,
                                                          const typename Setup<L>::Kind& kind);
#endif

/**
A setup for the layout `L`.

The base struct is the public type of a setup, `PFFFT_Setup` or `PFFFTD_Setup`. Its fields do not
depend on the layout, and `pffft_setup_head.h` defines them: the length N, and the number of lanes.
The functions in `api.hpp` read the number of lanes to find the right `L` (`eight_lanes()`).

@tparam L  the layout
*/
template <class L> struct Setup : SETUP_STRUCT
{
  using Vec        = Vec_t<L>;
  using Scalar     = Scalar_t<L>;
  using Thresholds = PassThresholds<L::has_wide>;

  /// The smallest length N of the complex transforms that `transform_top_interleaved()` runs.
  /// There, a pass also uninterleaves the input or interleaves the output. Shorter transforms are
  /// slower with such a pass on some CPUs (docs/tuning.md, "Choices that are the same on all
  /// CPUs").
  static constexpr int top_interleaved_min_length = 48;

  /// Everything in which real and complex transforms differ: the size of an element, and the
  /// thresholds. The thresholds come from the tuning (`pffft_tuning_t`).
  struct Kind
  {
    /// Real or complex.
    pffft_transform_t transform;

    /// True for a real transform.
    bool real;

    /// The number of vectors in an element: 1 in a real transform, 2 in a complex one.
    int vec_per_elem;

    /// The size of the largest array for which the last pass has radix 6. Used only for real
    /// transforms.
    size_t radix6_max;

    /// The size of the largest array that is not split.
    size_t split_max;

    /// A split transform with so many leaf blocks or more has a sweep for each level. This is a
    /// number of blocks. All other thresholds are sizes in bytes.
    size_t level_sweeps_min;

    /// The thresholds for the flags of the passes.
    Thresholds thresholds;
  };

  /// The number of complex vectors in an array of the transform. A complex vector is two vectors,
  /// the real and the imaginary parts.
  int Ncvec;

  /// Real or complex.
  typename L::TransformKind transform;

  /// All twiddles, as the top of this file describes them.
  AlignedMemory memory;

  /// The twiddles between the lanes, at the start of `memory`.
  const Vec* e;

  /// The passes. Each has a pointer to its twiddles in `memory`.
  Plan plan;

  /// Which functions run the transform.
  Route route;

#if PF_SHORT_TRANSFORMS
  /// The functions that run the whole transform, or null pointers.
  ShortFunctions<L> short_functions;
#endif

  /// Makes the setup from its factors. The members get their values in the order of their
  /// declaration, because some of them depend on those before. Then the constructor computes the
  /// twiddles.
  /// @param N         the length. It must be valid (`is_valid_size()`).
  /// @param kind      the kind of transform, with its thresholds
  /// @param factors   the factors of N / lanes
  /// @param twiddles  memory for all twiddles. The setup takes it over.
  Setup(int N, const Kind& kind, const Factors& factors, AlignedMemory&& twiddles)
  : Ncvec(factors.length * kind.vec_per_elem / 2)
  , transform(kind.transform)
  , memory(static_cast<AlignedMemory&&>(twiddles))
  , e(static_cast<const Vec*>(memory.get()))
  , plan(pass_plan(factors, pass_part(), kind))
  , route(find_route(plan, kind))
#if PF_SHORT_TRANSFORMS
  , short_functions(find_short_functions<L>(plan, kind))
#endif
  {
    // operator new below uses malloc(). The check is in a function, because it needs the complete
    // struct.
    static_assert(alignof(Setup) <= alignof(std::max_align_t), "Setup: aligned by malloc()");

    this->lanes = L::lanes;
    this->N     = N;
    setup_twiddles<L>(N, factors, kind.vec_per_elem, static_cast<Scalar*>(memory.get()),
                      pass_part());
  }

  /// Says whether the steps after the passes store whole lines. This is so if the first pass does,
  /// because it writes an array of the same size.
  /// @returns true if they do. Without `L::whole_lines`, this is a constant, so that the compiler
  ///          leaves out the steps for whole lines.
  bool whole_lines() const
  {
    return L::whole_lines && (plan.first()->flags & PASS_WHOLE_LINES) != 0;
  }

  /// Finds the twiddles of the passes in `memory`. They follow those between the lanes, which are S
  /// - S/lanes = 2 * Ncvec * (lanes - 1) scalars.
  /// @returns the first twiddle of the first pass
  Scalar* pass_part() const
  {
    return static_cast<Scalar*>(memory.get()) + 2 * Ncvec * (L::lanes - 1);
  }

  /// Allocates memory for a setup.
  ///
  /// The library uses only the C library. The global operators `new` and `delete` are in the
  /// runtime library of C++, so the setup has its own.
  ///
  /// @param size  the size in bytes
  /// @returns the memory, or a null pointer. In this case, the expression `new Setup(...)` gives a
  ///          null pointer too.
  static ALWAYS_INLINE(void*) operator new(std::size_t size) noexcept { return malloc(size); }

  /// Frees the memory of a setup.
  /// @param memory  the memory
  static ALWAYS_INLINE(void) operator delete(void* memory) { free(memory); }

  /// Takes the thresholds for one kind of transform from the tuning.
  /// @param transform  real or complex
  /// @param tuning     the thresholds for both kinds
  /// @returns the thresholds for this one
  static Kind kind_of(pffft_transform_t transform, const pffft_tuning_t& tuning)
  {
    Kind kind;
    kind.transform    = transform;
    kind.real         = L::has_real && (!L::has_complex || transform == PFFFT_REAL);
    kind.vec_per_elem = kind.real ? 1 : 2;
    kind.radix6_max   = tuning.radix6_max;

    Thresholds& thr = kind.thresholds;
    if (kind.real) {
      kind.split_max        = tuning.split_max_real;
      kind.level_sweeps_min = tuning.split_level_sweeps_min_real;
      thr.prefetch_min      = tuning.prefetch_min_real;
      thr.whole_lines_min   = tuning.whole_lines_min_real;
    } else {
      kind.split_max        = tuning.split_max_complex;
      kind.level_sweeps_min = tuning.split_level_sweeps_min_complex;
      thr.prefetch_min      = tuning.prefetch_min_complex;
      thr.whole_lines_min   = tuning.whole_lines_min_complex;
    }
    if constexpr (L::has_wide) {
      thr.rows_min = kind.real ? tuning.wide_rows_min_real : tuning.wide_rows_min_complex;
      thr.rows_max = kind.real ? tuning.wide_rows_max_real : tuning.wide_rows_max_complex;
      // real transforms have no [re | im] kernels
      thr.ri_min  = kind.real ? size_t(-1) : tuning.wide_ri_min_complex;
      thr.ri4_max = tuning.wide_ri4_max_complex;
      thr.ri6_max = tuning.wide_ri6_max_complex;
      thr.ri8_max = tuning.wide_ri8_max_complex;
    }
    return kind;
  }

  /// Computes the flags of a pass (`passes/pass_policy.hpp`). Only flags for which the layout has
  /// kernels are set.
  /// @param bytes  the size of the array that the pass gets
  /// @param t      the thresholds
  /// @returns the flags
  static int pass_flags(size_t bytes, const Thresholds& t)
  {
    int f = 0;
    if (L::prefetch)
      f |= (bytes >= t.prefetch_min ? PASS_PREFETCH : 0) |
           (bytes >= t.prefetch_min / 2 ? PASS_PREFETCH_IF_FIRST : 0);
    if (L::whole_lines && bytes >= t.whole_lines_min) f |= PASS_WHOLE_LINES;
    if constexpr (L::has_wide) {
      if (L::has_wide_rows && bytes >= t.rows_min && bytes <= t.rows_max) f |= PASS_TWO_ROWS;
      if (bytes >= t.ri_min)
        f |= (bytes <= t.ri4_max ? PASS_RE_IM_4 : 0) | (bytes <= t.ri6_max ? PASS_RE_IM_6 : 0) |
             (bytes <= t.ri8_max ? PASS_RE_IM_8 : 0);
    }
    return f;
  }

  /**
  Makes the plan.

  The plan has all arguments of the passes, also `l1` and `ido`. If the functions that run the
  passes computed these two, they would wait for a division in each pass, and short transforms would
  be slower.

  In a split transform, the first passes belong to the levels, one pass for each level. Such a pass
  gets one block of its level at a time, so its `l1` is 1. The passes after them transform the leaf
  blocks, and their `l1` counts from the start of a leaf block. The twiddles are always those of the
  whole transform.

  For example, a transform with the factors [5, 4, 4, 8] and one level has these passes. The array
  has 640 elements, and a leaf block has 128:

      radix (ip)            5      4      4      8
      l1 without a split    1      5     20     80
      l1 in the plan        1      1      4     16
      ido                 128     32      8      1

  @param factors  the factors of the length in one lane
  @param wa       the twiddles of the passes, in the order of `pass_twiddles()`
  @param kind     the kind of transform, with its thresholds
  @returns the plan
  */
  static Plan pass_plan(const Factors& factors, const Scalar* wa, const Kind& kind)
  {
    // All fields are set to zero, because a copy of the plan also reads the passes that are not
    // used.
    Plan plan{};
    int  blocks = 1;  // the pass gets one of so many equal parts of the array
    int  flags  = 0;  // the flags for such a part
    plan.levels =
        L::has_split ? Split<L>::split_levels(factors, kind.vec_per_elem, kind.split_max) : 0;
    // make_setup() in api.hpp gives longer real transforms to the layout with four lanes.
    assert(!plan.levels || !kind.real || L::has_split_real);
    factors.for_each_pass([&](int ip, int l1, int ido) {
      if (plan.count <= plan.levels) {
        blocks = l1;
        flags  = pass_flags(size_t(ip) * ido * kind.vec_per_elem * sizeof(Vec), kind.thresholds);
      }
      plan.pass[plan.count++]  = {wa, ip, l1 / blocks, ido, flags};
      wa                      += (ip - 1) * ido * kind.vec_per_elem;
    });
    return plan;
  }

  /// Chooses the functions that run a transform.
  /// @param plan  the plan
  /// @param kind  the kind of transform, with its thresholds
  /// @returns the route
  static Route find_route(const Plan& plan, [[maybe_unused]] const Kind& kind)
  {
    const int levels = plan.levels;
    Route     route  = {};  // all flags false
    route.odd_passes = (plan.count - levels) % 2 != 0;
    if constexpr (L::has_split) {
      // A complex transform can be composed if it has two levels or more. With one level, it has
      // only one sweep anyway. A real one can be composed if the sweeps can do the last pass of the
      // plan (Split::SplitSweepRadices).
      size_t leaves = 1;
      for (int l = 0; l < levels; ++l) leaves *= size_t(plan.pass[l].ip);
      if (leaves < kind.level_sweeps_min)
        route.composed = kind.real
                             ? levels >= 1 && Split<L>::SplitSweepRadices::has(plan.last()->ip)
                             : levels >= 2;

      /*
      In which array does the composed transform end? Each pass and each sweep changes the array.
      - With a sweep per level, there are as many sweeps as levels.
      - A composed complex transform has one sweep.
      - A composed real transform has one sweep too. But this sweep also does a pass, so together
        they change the array only once. The sweep adds nothing.
      If the numbers of changes differ by an odd number, the composed transform ends in the other
      array (composed_flip).

      In place, an ordered real transform needs a copy at the end if its first step would have to
      write over the input. With a sweep per level, this is so if odd_passes is false. For the
      composed transform, it is so
      - in the same case if composed_flip is false. Then composing costs no additional copy.
      - in the opposite case if composed_flip is true, that is, if odd_passes is true. Then
        composing costs a copy that the transform with a sweep per level does not need.
      So compose_in_place is false only if both are true.
      */
      if (route.composed) {
        route.composed_flip    = kind.real ? levels % 2 != 0 : levels % 2 == 0;
        route.compose_in_place = !route.composed_flip || !route.odd_passes;
      }
    }

    bool top_interleaved = false;  // whether transform_top_interleaved() runs it
    if constexpr (L::lanes != 1) {
      top_interleaved =
          !kind.real && !levels && plan.length() * L::lanes >= top_interleaved_min_length;
      route.top_interleaved_fwd =
          top_interleaved && SplitTop<L>::fused(plan.first()->ip, plan.first()->ido);
    }
    route.long_path = levels || top_interleaved;
    return route;
  }

  /// Makes a setup. `delete` frees it.
  /// @param N          the length. It must be valid (`is_valid_size()`).
  /// @param transform  real or complex
  /// @param tuning     the thresholds
  /// @returns the setup, or a null pointer if there is not enough memory
  static Setup* make_setup(int N, pffft_transform_t transform, const pffft_tuning_t& tuning)
  {
    const Kind    kind = kind_of(transform, tuning);
    const int     n    = N / L::lanes;
    AlignedMemory twiddles(size_t(n) * kind.vec_per_elem * sizeof(Vec));
    if (!twiddles) return nullptr;
    Factors factors = kind.real ? factorize_real<L>(n, kind.radix6_max) : factorize_complex<L>(n);
    if constexpr (L::has_split_radix8) {
      if (!kind.real &&
          size_t(n) * kind.vec_per_elem * sizeof(Vec) >= tuning.split_radix8_min_complex)
        factors = Split<L>::split_factors(factors, kind.split_max);
    }
    return new Setup(N, kind, factors, static_cast<AlignedMemory&&>(twiddles));
  }
};

}  // namespace

#endif  // PFFFT_FFT_SETUP_HPP
