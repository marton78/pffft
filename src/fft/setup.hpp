// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// Setup, and how it is made: the thresholds of its tuning, the plan of the passes, the route of the
// transform.
//
// Contract: make_setup takes a valid length (is_valid_size). It returns a null pointer if there is
// no memory. `delete` frees a setup. No function changes a setup later, except that a build that
// dispatches adds the variant (pffft_dispatch_variant.hpp).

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

#include <cstddef>
#include <cstdlib>

namespace {

// Which drivers run a transform, and in which array it ends. split.hpp describes what "composed"
// means.
struct Route
{
  // transform_long runs the transform: it is split, or transform_top_interleaved takes it
  bool long_path;
  // transform_top_interleaved: the first pass of the forward transform can read the interleaved
  // input (cfftf_interleaved_ps)
  bool top_interleaved_fwd;
  // A split transform moves its data in one sweep over all levels, not in one per level.
  bool composed;
  // An ordered real transform is composed in place too. This is false if only the composed one
  // would need a copy at the end. In place, the transform then sweeps per level.
  bool compose_in_place;
  // The number of passes is odd: of a leaf block if the transform is split, else of the transform.
  // Each pass changes the array, so the driver chooses the array for the first step by this.
  bool odd_passes;
  // The composed transform ends in the other array than the one with a sweep per level.
  bool composed_flip;
};

#if PF_SHORT_TRANSFORMS
template <class L> struct Setup;
// The functions for the whole transform with this plan, if there are any (short_transform.hpp).
// There are none if the tuning asks for prefetches or for whole-line stores in arrays of this size:
// the functions have neither.
template <class L> ShortFunctions<L> find_short_functions(const Plan&                    plan,
                                                          const typename Setup<L>::Kind& kind);
#endif

// A setup. The base struct is the public type of a setup. It is defined in pffft_setup_head.h, and
// has the fields that do not depend on the layout: the length N, and the lanes, in which the
// functions of the API find the layout that made the setup (eight_lanes() in api.hpp).
template <class L> struct Setup : SETUP_STRUCT
{
  using Vec        = Vec_t<L>;
  using Scalar     = Scalar_t<L>;
  using Thresholds = PassThresholds<L::has_wide>;

  // The smallest length N of the complex transforms of transform_top_interleaved, whose first or
  // last pass also uninterleaves or interleaves the data. Shorter transforms are slower with such a
  // pass on some CPUs (docs/tuning.md).
  static constexpr int top_interleaved_min_length = 48;

  // What differs between real and complex transforms: the size of an element, and the thresholds of
  // the tuning (pffft_tuning_t).
  struct Kind
  {
    pffft_transform_t transform;
    bool              real;
    int               vec_per_elem;  // the vectors of an element: 1 real, 2 complex
    size_t            radix6_max;    // real only
    size_t            split_max;
    size_t            level_sweeps_min;  // a number of leaf blocks. The others are bytes.
    Thresholds        thresholds;        // those of the passes
  };

  // The array of a transform has S scalars: S = N for a real transform,
  // S = 2*N for a complex one.
  int               Ncvec;  // the number of complex vectors in the array, S/(2*lanes)
  pffft_transform_t transform;
  // All twiddles, S scalars (2*Ncvec vectors). The first S - S/lanes are those between the lanes
  // (none with one lane), the last S/lanes those of the passes.
  AlignedMemory memory;
  const Vec*    e;  // in memory: the twiddles between the lanes. The plan has those of the passes.
  Plan          plan;
  Route         route;

#if PF_SHORT_TRANSFORMS
  ShortFunctions<L> short_functions;
#endif

  // N must be a valid length (is_valid_size). The setup takes over the memory `twiddles`, which has
  // room for all of them. The members get their values in the order of their declaration. Then the
  // constructor computes the twiddles.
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
    // The check is in a function, because it needs the complete struct.
    static_assert(alignof(Setup) <= alignof(std::max_align_t), "Setup: aligned by malloc()");

    this->lanes = L::lanes;
    this->N     = N;
    setup_twiddles<L>(N, factors, kind.vec_per_elem, static_cast<Scalar*>(memory.get()),
                      pass_part());
  }

  // Whether the steps after the passes store whole lines. Their arrays are as large as those of
  // the first pass.
  bool whole_lines() const { return (plan.first()->flags & PASS_WHOLE_LINES) != 0; }

  // where the twiddles of the passes start in memory: after S - S/lanes scalars
  Scalar* pass_part() const
  {
    return static_cast<Scalar*>(memory.get()) + 2 * Ncvec * (L::lanes - 1);
  }

  // The library uses the C library only. The global operators new and delete are in the runtime
  // of C++. `new` gives a null pointer if there is no memory.
  static ALWAYS_INLINE(void*) operator new(std::size_t size) noexcept { return malloc(size); }

  static ALWAYS_INLINE(void) operator delete(void* memory) { free(memory); }

  // the thresholds of the tuning for a real or a complex transform
  static Kind kind_of(pffft_transform_t transform, const pffft_tuning_t& tuning)
  {
    Kind kind;
    kind.transform    = transform;
    kind.real         = L::has_real && transform == PFFFT_REAL;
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

  // the flags of a pass that gets an array of `bytes`
  static int pass_flags(size_t bytes, const Thresholds& t)
  {
    int f = 0;
    if (L::prefetch)
      f |= (bytes >= t.prefetch_min ? PASS_PREFETCH : 0) |
           (bytes >= t.prefetch_min / 2 ? PASS_PREFETCH_IF_FIRST : 0);
    if (L::whole_lines && bytes >= t.whole_lines_min) f |= PASS_WHOLE_LINES;
    if constexpr (L::has_wide) {
      if (bytes >= t.rows_min && bytes <= t.rows_max) f |= PASS_TWO_ROWS;
      if (bytes >= t.ri_min)
        f |= (bytes <= t.ri4_max ? PASS_RE_IM_4 : 0) | (bytes <= t.ri6_max ? PASS_RE_IM_6 : 0) |
             (bytes <= t.ri8_max ? PASS_RE_IM_8 : 0);
    }
    return f;
  }

  // The plan of a transform with these factors and the twiddles wa (pass_twiddles).
  //
  // The drivers read all arguments of a pass from the plan. A driver that computes l1 and ido waits
  // for a division in each pass. This would make short transforms slower.
  //
  // The pass of a split level gets one block of this level at a time, so its l1 is 1. The passes of
  // the leaf blocks count l1 from the start of a leaf block. The twiddles are those of the whole
  // transform.
  static Plan pass_plan(const Factors& factors, const Scalar* wa, const Kind& kind)
  {
    // All zero: the function returns the plan, and a copy reads the unused passes too.
    Plan plan{};
    int  blocks = 1;  // the array that the pass gets is one of so many blocks
    int  flags  = 0;  // the flags for an array of this size
    plan.levels =
        L::has_split ? Split<L>::split_levels(factors, kind.vec_per_elem, kind.split_max) : 0;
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

  // the route of a transform with this plan (Route)
  static Route find_route(const Plan& plan, [[maybe_unused]] const Kind& kind)
  {
    const int levels = plan.levels;
    Route     route  = {};  // all flags false
    route.odd_passes = (plan.count - levels) % 2 != 0;
    if constexpr (L::has_split) {
      // A complex transform can compose from two levels on: with one level there is only one sweep.
      // A real one can if its sweeps can do the last pass of the plan (SplitSweepRadices).
      size_t leaves = 1;
      for (int l = 0; l < levels; ++l) leaves *= size_t(plan.pass[l].ip);
      if (leaves < kind.level_sweeps_min)
        route.composed = kind.real
                             ? levels >= 1 && Split<L>::SplitSweepRadices::has(plan.last()->ip)
                             : levels >= 2;

      // A sweep per level changes the array once per level. The single sweep of a composed
      // transform changes it once if the transform is complex. In a real one it also does a pass,
      // so it does not add a change. If the difference is odd, the result is in the other array.
      //
      // In place, an ordered real transform needs a copy at the end if its first step would write
      // over the input. With a sweep per level, this is so if odd_passes is false. If composed_flip
      // is false, the composed transform needs the copy in the same case. If it is true, it needs
      // the copy in the other case. So the transform composes in place unless only the composed one
      // needs the copy.
      if (route.composed) {
        route.composed_flip    = kind.real ? levels % 2 != 0 : levels % 2 == 0;
        route.compose_in_place = !route.composed_flip || !route.odd_passes;
      }
    }

    bool top_interleaved = false;  // transform_top_interleaved takes the transform
    if constexpr (L::lanes != 1) {
      top_interleaved =
          !kind.real && !levels && plan.length() * L::lanes >= top_interleaved_min_length;
      route.top_interleaved_fwd =
          top_interleaved && SplitTop<L>::fused(plan.first()->ip, plan.first()->ido);
    }
    route.long_path = levels || top_interleaved;
    return route;
  }

  static Setup* make_setup(int N, pffft_transform_t transform, const pffft_tuning_t& tuning)
  {
    const Kind    kind = kind_of(transform, tuning);
    const int     n    = N / L::lanes;
    AlignedMemory twiddles(size_t(n) * kind.vec_per_elem * sizeof(Vec));
    if (!twiddles) return nullptr;
    const Factors factors =
        kind.real ? factorize_real<L>(n, kind.radix6_max) : factorize_complex<L>(n);
    return new Setup(N, kind, factors, static_cast<AlignedMemory&&>(twiddles));
  }
};

}  // namespace

#endif  // PFFFT_FFT_SETUP_HPP
