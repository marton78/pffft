// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `Transform`: runs a transform from its input to its output.

The C functions of pffft call `Transform::transform_with_work()` or
`Transform::transform_on_stack()` (`api.hpp`), except for the shortest transforms, which have
functions of their own (`short_transform.hpp`). This file decides which steps run, one after the
other, and in which array each step writes. The steps themselves are in other files.
docs/glossary.md explains the terms.

**The steps.** The setup decides how many lanes a transform has (`make_setup()` in `api.hpp`). With
more than one lane, the steps are:

    forward                                      backward
    complex: uninterleave the input              reorder the spectrum, if it is ordered
    the passes                                   preprocess
    finalize                                     the passes
    reorder the spectrum, if it is ordered       complex: interleave the output

Neighbouring steps are fused where this is possible, to save a sweep over the array. Finalize and
reorder are always one step, and so are reorder and preprocess (`steps/`). In complex transforms of
length 48 or more, the first pass uninterleaves the input if it can, and the last step interleaves
the output. With one lane, there are only the passes and, for an ordered real transform, the
reorder.

**The arrays.** A transform has three: the input, the output `out`, and the work array `work`. Each
step reads one array and writes another one. After the first step, the data go back and forth
between `out` and `work`. The last step must write `out`. So the number of steps decides which array
the first step has to write. The code calls this array `a`, and the other one `b`. If a transform
has several lanes and is not split, `a` is `work` if the number of passes is odd, and `out` if it is
even. For example, a forward real transform with three passes writes

    pass 1: work    pass 2: out    pass 3: work    finalize: out

A sweep that only uninterleaves the input is not counted here. It comes before these steps and
writes `b`, so the first pass still writes `a`.

In a split transform, the sweeps that merge or divide the blocks are steps too. `transform_long()`
chooses the arrays there. In split complex transforms, `a` and `b` have changed places: the first
step writes `b` (`split_cplx()`).

**In place.** The input can be the same array as the output. If `a` is `work`, nothing changes. But
if `a` is `out`, the first step would write over its own input. There are three cases:

1. The first step can do that, because it reads each part of the input before it writes there. Then
   nothing changes either.
2. The first step cannot do that, but a later step can work in place, that is, read and write the
   same array. Then the first step writes `work` instead of `out`, the next step writes `out`
   instead of `work`, and so on. The step that works in place ends this: from there on, each step
   writes the same array as in a transform that is not in place.
3. No step can work in place. Then all steps write the other array, as in case 2, and the result
   ends in `work`. The transform copies it to the output.

For example, a forward real transform with two passes, whose spectrum is not ordered, is of the
second kind:

    input and output differ    pass 1: out     pass 2: work    finalize: out
    in place                   pass 1: work    pass 2: out     finalize: out, in place

If `a` is `out`, the transforms belong to these cases (split complex transforms: if `b` is `out`):

    several lanes    complex, forward                  case 1: the first pass, which uninterleaves
                     complex, backward, not ordered    case 1: preprocess
                     complex, backward, ordered        case 2: the first pass after the reorder
                     real, forward, not ordered        case 2: finalize
                     real, backward, not ordered       case 1: preprocess
                     real, ordered                     case 3
    one lane         real, backward, ordered           case 1: the reorder
                     real, forward, ordered            case 2: the reorder
                     all others                        case 3

In a split transform, the first pass is in the same sweep as the reorder. So "the first pass after
the reorder" is the second one there.

A forward complex transform whose first pass cannot uninterleave is in none of these cases. Such a
transform is never split. If `a` is `out`, the sweep that uninterleaves writes `work`, and then the
first pass writes `out`. If `a` is `work`, this sweep works in place.

**Which function runs what.**

    transform_on_stack()                   puts a work array on the stack
      transform_with_work()                has a work array
        transform_one_lane()               the layout with one lane
        transform_many_lanes()             four or eight lanes. It runs these itself: real
                                           transforms that are not split, and complex ones
                                           shorter than 48.
          transform_long()                 four lanes: all other transforms. Eight lanes: the
                                           split ones. It runs the split real ones itself.
            split_cplx()                   split complex transforms
            transform_top_interleaved()    complex ones of length 48 or more, not split
          transform_top_interleaved()      eight lanes, not split: called directly

With `PFFFT_DISABLE_LONG_TRANSFORMS`, no transform is split. Then there is no `transform_long()`,
and four lanes call `transform_top_interleaved()` directly too.

The setup knows in advance which of them runs, and whether the number of passes is odd (`Route` in
`setup.hpp`). In a split transform, this is the number of passes of a leaf block.
*/

#ifndef PFFFT_FFT_TRANSFORM_HPP
#define PFFFT_FFT_TRANSFORM_HPP

#include "../pf_stack_array.hpp"
#include "../pffft_config.h"
#include "../simd/pf_backend.h"
#include "direction.hpp"
#include "layout.hpp"
#include "passes/passes.hpp"
#include "setup.hpp"
#include "sizes.hpp"
#include "split.hpp"
#include "split_top.hpp"
#include "steps/reorder.hpp"
#include "steps/steps_complex.hpp"
#include "steps/steps_real.hpp"
#include "steps/steps_real4.hpp"
#include "steps/steps_real8.hpp"

#include <cassert>

namespace {

/// Runs a transform with a work array, by a call of the C function `transform_main_lanes()` in
/// `api.hpp`. The definition is in `api.hpp` too.
///
/// Only `transform_on_stack()` calls this function, and only if the main layout has one lane. The
/// comment there says why.
///
/// @param setup      the setup
/// @param input      the signal (forward) or the spectrum (backward)
/// @param output     the result
/// @param scratch    the work array
/// @param direction  forward or backward
/// @param ordered    true if the spectrum is in the canonical order
ALWAYS_INLINE(void)
call_transform(const Setup<MainLayout>* setup, const Scalar* input, Scalar* output,
               MainLayout::Vec* scratch, Direction direction, bool ordered);

/**
The transforms of one layout.

What the layouts can do differs:
- With four lanes, there are all transforms, and long ones are split.
- With eight lanes, there are the complex transforms, and the real ones if the backend has them
  (`L::has_real`). Long complex ones are split if the backend can do that (`L::has_split`). Real
  ones are never split.
- With one lane, there are all transforms. They are never split, and have no finalize and no
  preprocess.
- With `PFFFT_DISABLE_LONG_TRANSFORMS`, no layout splits transforms.

Most functions have the parameters `out` and `work`, the output and the work array. The result of a
function that returns a `Vec*` is in one of these two arrays, and the function returns that array.
With the others, the result is in `out`.

**The calls of the passes.** The functions here call the drivers of the passes (`passes/passes.hpp`)
with the input and two arrays, which the passes write in turn:

    rfftf1_ps(first, end, in, x, y)                 the first pass writes y, or x if y is the input
    rfftb1_ps(...), cfftf1_ps(...)                  the same
    cfftb_interleaved_ps(...)                       the same
    cfftf_interleaved_ps(first, end, in, x, y)      the first pass writes x, also if x is the input

They return the array that the last pass has written. `Passes<L>::other(p, x, y)` is the one of the
arrays x and y that is not p.

@tparam L  the layout
*/
template <class L> struct Transform
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// The number of lanes.
  static constexpr int lanes = L::lanes;

  /// Runs the last step of a forward complex transform: finalize, fused with the reorder if the
  /// transform is ordered.
  /// @param setup    the setup
  /// @param in       the output of the passes
  /// @param out      the spectrum, in another array than `in`
  /// @param ordered  true if the spectrum gets the canonical order
  static ALWAYS_INLINE(void) cplx_finish(const Setup<L>* setup, const Vec* in, Vec* out,
                                         bool ordered)
  {
    if (ordered)
      CplxSteps<L>::cplx_finalize_reorder(setup->Ncvec, in, out, setup->e, setup->whole_lines());
    else CplxSteps<L>::cplx_finalize(setup->Ncvec, in, out, setup->e);
  }

  /// Runs the last step of a forward real transform: finalize, fused with the reorder if the
  /// transform is ordered.
  /// @param setup    the setup
  /// @param in       the output of the passes
  /// @param out      the spectrum. It can be the same array as `in` if `ordered` is false.
  /// @param ordered  true if the spectrum gets the canonical order
  static ALWAYS_INLINE(void) real_finish(const Setup<L>* setup, const Vec* in, Vec* out,
                                         bool ordered)
  {
    if (ordered)
      RealSteps<L>::real_finalize_reorder(setup->Ncvec, in, out, setup->e, setup->whole_lines());
    else RealSteps<L>::real_finalize(setup->Ncvec, in, out, setup->e);
  }

  /// Runs the step before the passes of a backward complex transform: preprocess, fused with the
  /// reorder if the transform is ordered.
  /// @param setup    the setup
  /// @param in       the spectrum
  /// @param out      the input for the passes. It can be the same array as `in` if `ordered` is
  ///                 false.
  /// @param ordered  true if the spectrum has the canonical order
  static ALWAYS_INLINE(void) cplx_prepare(const Setup<L>* setup, const Vec* in, Vec* out,
                                          bool ordered)
  {
    if (ordered) CplxSteps<L>::cplx_reorder_preprocess(setup->Ncvec, in, out, setup->e);
    else CplxSteps<L>::cplx_preprocess(setup->Ncvec, in, out, setup->e);
  }

  /// Runs the step before the passes of a backward real transform: preprocess, fused with the
  /// reorder if the transform is ordered.
  /// @param setup    the setup
  /// @param in       the spectrum
  /// @param out      the input for the passes. It can be the same array as `in` if `ordered` is
  ///                 false.
  /// @param ordered  true if the spectrum has the canonical order
  static ALWAYS_INLINE(void) real_prepare(const Setup<L>* setup, const Vec* in, Vec* out,
                                          bool ordered)
  {
    if (ordered) RealSteps<L>::real_reorder_preprocess(setup->Ncvec, in, out, setup->e);
    else RealSteps<L>::real_preprocess(setup->Ncvec, in, out, setup->e);
  }

  /// Separates the real and the imaginary parts of the interleaved input of a complex transform.
  /// @param Ncvec  the number of complex vectors
  /// @param in     the interleaved input
  /// @param out    the result: vectors of real and of imaginary parts in turn. It can be the same
  ///               array as `in`.
  static ALWAYS_INLINE(void) uninterleave(int Ncvec, const Vec* in, Vec* out)
  {
    for (int k = 0; k < Ncvec; ++k) {
      UNINTERLEAVE2_AT(in, k * 2, out[k * 2], out[k * 2 + 1]);
    }
  }

  /// Copies an array of a transform.
  /// @param Ncvec  the number of complex vectors, half the number of vectors
  /// @param in     the array to copy
  /// @param out    the copy, another array
  static ALWAYS_INLINE(void) copy_vectors(int Ncvec, const Vec* in, Vec* out)
  {
    for (int k = 0; k < Ncvec; ++k) {
      // For vectors of 16 bytes, the loop reads two before it writes. Clang can then copy both with
      // one AVX register. Other vectors get no variables: if a vector has two registers (double on
      // Arm), the compilers also write such variables to the stack.
      if constexpr (sizeof(Vec) == 16) {
        const Reg a = in[2 * k], b = in[2 * k + 1];
        out[2 * k]     = a;
        out[2 * k + 1] = b;
      } else {
        out[2 * k]     = in[2 * k];
        out[2 * k + 1] = in[2 * k + 1];
      }
    }
  }

  /**
  Runs a complex transform that is not split. If possible, a pass also uninterleaves the input or
  interleaves the output, so that this needs no sweep of its own.

  - Forward: the first pass uninterleaves the input (`Passes::cfftf_interleaved_ps()`). It needs a
    radix of 3, 4 or 5 and an `ido` that is a multiple of 4 (`Route::top_interleaved_fwd`).
    Otherwise, uninterleave is a step of its own.
  - Backward: the last pass interleaves the output (`Passes::cfftb_interleaved_ps()`). This is
    always possible.

  @param setup      the setup
  @param in         the input. It can be the same array as `out`.
  @param out        the output
  @param work       the work array
  @param direction  forward or backward
  @param ordered    true if the spectrum is in the canonical order
  @returns the array with the result, always `out`
  */
  static NEVER_INLINE(Vec*) transform_top_interleaved(const Setup<L>* setup, const Vec* in,
                                                      Vec* out, Vec* work, Direction direction,
                                                      bool ordered)
  {
    const Plan& plan = setup->plan;
    Vec*        a    = setup->route.odd_passes ? work : out;
    Vec*        b    = Passes<L>::other(a, out, work);
    if (direction == PFFFT_FORWARD) {
      const Vec* passed;
      if (setup->route.top_interleaved_fwd) {
        passed = Passes<L>::cfftf_interleaved_ps(plan.first(), plan.end(), in, a, b);
      } else {
        uninterleave(setup->Ncvec, in, b);
        passed =
            Passes<L>::cfftf1_ps(plan.first(), plan.end(), b, out, work, sign_of(PFFFT_FORWARD));
      }
      cplx_finish(setup, passed, out, ordered);
      return out;
    }
    const Pass* first = plan.first();
    // This transform is in place, its number of passes is even, and the reorder cannot write over
    // its input. So the reorder writes b, and the first pass works in place there. The second pass
    // then writes a, as in a transform that is not in place.
    if (in == a && ordered) {
      a = b;
      cplx_prepare(setup, in, a, true);
      SplitTop<L>::first_backward_pass_in_place(first->ip, first->ido, a, first->wa, first->flags);
      ++first;
    } else {
      cplx_prepare(setup, in, a, ordered);
    }
    return Passes<L>::cfftb_interleaved_ps(first, plan.end(), a, out, work);
  }

  /**
  Runs the transforms for which `Route::long_path` is true: the split ones, and those of
  `transform_top_interleaved()`. With eight lanes, only the split ones come here.

  The function is not inlined, because `transform_many_lanes()` has to stay small. In a short
  transform, that function takes a large part of the time.

  @param setup      the setup
  @param in         the input. It can be the same array as `out`.
  @param out        the output
  @param work       the work array
  @param direction  forward or backward
  @param ordered    true if the spectrum is in the canonical order
  @returns the array with the result: `out`, or `work` for some ordered real transforms in place
  */
  static NEVER_INLINE(Vec*) transform_long(const Setup<L>* setup, const Vec* in, Vec* out,
                                           Vec* work, Direction direction, bool ordered)
  {
    const Route& route = setup->route;
    const Plan&  plan  = setup->plan;
    // With eight lanes, transform_many_lanes() calls transform_top_interleaved() itself. A second
    // call here, which needs the result, would cost that function its tail calls with Clang.
    if (L::has_complex && lanes == 4 && !plan.levels)
      return transform_top_interleaved(setup, in, out, work, direction, ordered);
    assert(plan.levels);

    // An ordered real transform in place may have to copy its result at the end (case 3 at the top
    // of this file). Whether this is so depends on the number of its steps, and the number is
    // different with one sweep for all levels (composed) and with a sweep per level. If only the
    // composed transform would have to copy, compose_in_place is false, and the transform is not
    // composed.
    const bool forward = direction == PFFFT_FORWARD;
    const bool cplx    = !L::has_split_real || setup->transform == PFFFT_COMPLEX;
    const bool composed =
        route.composed && (cplx || !ordered || in != out || route.compose_in_place);
    // a is the array for the first step of a real transform. If composed_flip is true, a composed
    // transform ends in the other array than one with a sweep per level, so it has to start in the
    // other one too. In a complex transform, the first step writes b (split_cplx()).
    Vec* a = route.odd_passes != (composed && route.composed_flip) ? work : out;
    Vec* b = Passes<L>::other(a, out, work);
    if (cplx) return split_cplx(setup, in, a, b, direction, ordered, composed);

    if constexpr (L::has_split_real) {
      // The first step of a real transform would write over its input. Preprocess can do that, but
      // only in a backward transform that is not ordered. In the others, the first step writes the
      // work array. Then the passes of a forward transform end in out. If it is not ordered,
      // finalize works in place there. An ordered transform ends in the work array.
      if (in == a && (forward || ordered)) {
        a = b;
        b = out;
      }
      if (forward) {
        const Vec* passed = Split<L>::rfftf_split_ps(plan, plan.first(), in, a, b, composed);
        Vec*       result = ordered ? Passes<L>::other(passed, out, work) : out;
        real_finish(setup, passed, result, ordered);
        return result;
      }
      real_prepare(setup, in, a, ordered);
      return Split<L>::rfftb_split_ps(plan, plan.first(), a, b, composed);
    }
  }

  /**
  Runs a split complex transform. It has three steps:

  1. The step before the passes and the first pass, in one sweep from the input to `b`
     (`split_top.hpp`). `SplitTop` can do this for every split transform: such a transform has at
     least three passes, so its first radix is 3, 4, 5 or 8, and the `ido` of this pass is a
     multiple of 4.
  2. The transforms of the blocks (`split.hpp`). All of them end in the same array, `a` or `b`.
  3. The last sweep, into the other array. It merges the blocks, fused with the step after the
     passes.

  In place, `b` can be the input. Step 1 can write over it, except in an ordered backward transform,
  because the reorder cannot work in place. In this case, step 1 writes `a`, and then the first pass
  of each block works in place there.

  @param setup      the setup
  @param in         the input. It can be the same array as `a` or `b`.
  @param a, b       one of them is the output, the other one the work array. `transform_long()`
                    chooses `b`, the array that step 1 writes, so that step 3 writes the output.
  @param direction  forward or backward
  @param ordered    true if the spectrum is in the canonical order
  @param composed   true if step 3 merges the blocks of all levels (`split.hpp`)
  @returns the array with the result, always the output
  */
  static Vec* split_cplx(const Setup<L>* setup, const Vec* in, Vec* a, Vec* b, Direction direction,
                         bool ordered, bool composed)
  {
    const Plan& plan    = setup->plan;
    const Pass* first   = plan.first();
    const bool  forward = direction == PFFFT_FORWARD;

    // the array for the output of step 1
    Vec* top = b;
    if (forward) {
      Split<L>::split_top_ps(*first, SplitTopMode::uninterleave, in, b, nullptr, nullptr, 0);
    } else {
      const SplitTopMode mode =
          ordered ? SplitTopMode::reorder_preprocess : SplitTopMode::preprocess;
      if (in == b && ordered) top = a;
      // Preprocess needs an array for intermediate results, except before radix 8. This is a, or an
      // array on the stack if the transform is in place.
      if (SplitTop<L>::is_radix8(first->ip))
        Split<L>::split_top_ps(*first, mode, in, top, setup->e, nullptr, 0);
      else if (in == a || in == b) Split<L>::split_top_stack_ps(*first, mode, in, top, setup->e);
      else Split<L>::split_top_ps(*first, mode, in, b, setup->e, a, SplitTop<L>::chunk_bytes);
    }

    const Vec* blocks  = Split<L>::cfft_split_sub_ps(plan, first, top, a, b, direction, composed);
    Vec*       result  = Passes<L>::other(blocks, a, b);
    const bool reorder = forward && ordered, lines = forward && setup->whole_lines();
    if (composed)
      CplxSteps<L>::split_cplx_last_composed(plan, blocks, result, setup->e, direction, reorder,
                                             lines);
    else CplxSteps<L>::split_cplx_last(plan, blocks, result, setup->e, direction, reorder, lines);
    return result;
  }

  /**
  Runs a transform in the layout with one lane. It has little in common with the other layouts:
  there is nothing to interleave, no finalize and no preprocess. The reorder of an ordered real
  transform is a step of its own.

  @param setup      the setup
  @param in         the input. It can be the same array as `out`.
  @param out        the output
  @param work       the work array
  @param direction  forward or backward
  @param ordered    true if the spectrum is in the canonical order
  */
  static ALWAYS_INLINE(void) transform_one_lane(const Setup<L>* setup, const Scalar* in,
                                                Scalar* out, Vec* work, Direction direction,
                                                bool ordered)
  {
    const Plan& plan = setup->plan;

    // Length 1: there are no passes that write the output. __builtin_expect tells the compiler that
    // this is rare.
    if (__builtin_expect(plan.count == 0, 0)) {
      Scalar re = in[0], im = in[1];
      out[0] = re;
      out[1] = im;
      return;
    }

    if (setup->transform == PFFFT_COMPLEX) ordered = false;  // both orders are the same
    // The first step writes a, and the last one has to write out. The steps are the passes, and the
    // reorder if the transform is ordered. So a is out if their number is odd. In place, a can be
    // the input. The reorder can work in place: as the first step (backward), it writes over the
    // input. In a forward transform, the first pass writes b instead, and the reorder at the end
    // works in place. A transform without a reorder also writes b first, and ends with a copy.
    Vec* a = setup->route.odd_passes != ordered ? out : work;
    Vec* b = Passes<L>::other(a, out, work);
    Vec* result;
    if (direction == PFFFT_FORWARD) {
      if (setup->transform == PFFFT_REAL)
        result = Passes<L>::rfftf1_ps(plan.first(), plan.end(), in, b, a);
      else
        result = Passes<L>::cfftf1_ps(plan.first(), plan.end(), in, b, a, sign_of(PFFFT_FORWARD));
      if (ordered) {
        Reorder<L>::zreorder(setup, result, out, PFFFT_FORWARD);
        result = out;
      }
    } else {
      if (ordered) {
        Reorder<L>::zreorder(setup, in, a, PFFFT_BACKWARD);
        in = a;
      }
      if (setup->transform == PFFFT_REAL)
        result = Passes<L>::rfftb1_ps(plan.first(), plan.end(), in, b, a);
      else
        result = Passes<L>::cfftf1_ps(plan.first(), plan.end(), in, b, a, sign_of(PFFFT_BACKWARD));
    }
    if (result != out) {
      // only possible in place
      assert(in == out);
      copy_vectors(setup->Ncvec, result, out);
    }
  }

  /**
  Runs a transform in a layout with four or eight lanes. If `Route::long_path` is true, the function
  calls `transform_long()` or `transform_top_interleaved()`. It runs the others itself: the real
  transforms that are not split, and the complex ones shorter than 48.

  @param setup      the setup
  @param finput     the input. It can be the same array as `foutput`.
  @param foutput    the output
  @param work       the work array
  @param direction  forward or backward
  @param ordered    true if the spectrum is in the canonical order
  */
  static ALWAYS_INLINE(void) transform_many_lanes(const Setup<L>* setup, const Scalar* finput,
                                                  Scalar* foutput, Vec* work, Direction direction,
                                                  bool ordered)
  {
    const int   Ncvec = setup->Ncvec;
    const Plan& plan  = setup->plan;
    const Vec*  in    = as_vectors<L>(finput);
    Vec*        out   = as_vectors<L>(foutput);
    Vec*        a     = setup->route.odd_passes ? work : out;  // the array for the first step
    Vec*        result;

    assert(VALIGNED(finput) && VALIGNED(foutput));

    if ((L::has_split || L::has_complex) && setup->route.long_path) {
      // With eight lanes, the transforms that are not split are called directly. Many of them are
      // short, and the call of transform_long() would cost time.
      if (L::has_split && (lanes == 4 || plan.levels)) {
        if constexpr (L::has_split)
          result = transform_long(setup, in, out, work, direction, ordered);
      } else result = transform_top_interleaved(setup, in, out, work, direction, ordered);
    } else if (direction == PFFFT_FORWARD) {
      Vec*       b = Passes<L>::other(a, out, work);
      const Vec* passed;
      if (L::has_real && setup->transform == PFFFT_REAL) {
        if constexpr (L::has_real) {
          passed = Passes<L>::rfftf1_ps(plan.first(), plan.end(), in, b, a);
          result = ordered ? Passes<L>::other(passed, out, work) : out;
          real_finish(setup, passed, result, ordered);
        }
      } else {
        uninterleave(Ncvec, in, b);
        passed = Passes<L>::cfftf1_ps(plan.first(), plan.end(), b, a, b, sign_of(PFFFT_FORWARD));
        result = Passes<L>::other(passed, out, work);
        cplx_finish(setup, passed, result, ordered);
      }
    } else {
      if (L::has_real && setup->transform == PFFFT_REAL) {
        if constexpr (L::has_real) {
          // The reorder cannot work in place. So the transform ends in the work array, and is
          // copied below.
          if (in == a && ordered) a = work;
          real_prepare(setup, in, a, ordered);
          result = Passes<L>::rfftb1_ps(plan.first(), plan.end(), a, out, work);
        }
      } else {
        // The input is never a here, also not in place: a complex transform shorter than 48 has a
        // single pass, so a is the work array.
        cplx_prepare(setup, in, a, ordered);
        result =
            Passes<L>::cfftf1_ps(plan.first(), plan.end(), a, out, work, sign_of(PFFFT_BACKWARD));
        for (int k = 0; k < Ncvec; ++k) {
          INTERLEAVE2_AT(result[k * 2], result[k * 2 + 1], result, k * 2);
        }
      }
    }

    if (L::has_real && result != out) {
      // only an ordered real transform in place
      assert(in == out && ordered && setup->transform == PFFFT_REAL);
      copy_vectors(Ncvec, result, out);
    }
  }

  /**
  Runs a transform with a work array.

  @param setup      the setup
  @param finput     the input. It can be the same array as `foutput`.
  @param foutput    the output
  @param scratch    the work array, not a null pointer
  @param direction  forward or backward
  @param ordered    true if the spectrum is in the canonical order
  */
  static ALWAYS_INLINE(void) transform_with_work(const Setup<L>* setup, const Scalar* finput,
                                                 Scalar* foutput, Vec* scratch, Direction direction,
                                                 bool ordered)
  {
    /*
    The passes prefetch memory a little before the start or after the end of the three arrays: the
    input, the output and the work array (x86 only). The CPU ignores such a prefetch. But C++ does
    not even allow a program to compute a pointer that lies outside its array. So a compiler that
    can see the arrays may assume that no such pointer exists, and generate wrong code.

    The empty asm statements prevent that. They tell the compiler that they may change the three
    pointers. After them, the compiler does not know which arrays the pointers belong to.

    Without prefetches, all pointers stay inside the arrays or point directly after their end, which
    C++ allows. Then no asm is needed.

    There are two statements because a single one makes a loop longer with Clang, and three add
    instructions with GCC.

    The condition asks whether the layout has any prefetches: `L::prefetch` is about the kernels of
    `PASS_PREFETCH`. The kernels with wide registers have some prefetches of their own, unless the
    build has none at all (`prefetch_code` in `pffft_config.h`).
    */
    if constexpr (L::prefetch || (prefetch_code && L::has_wide)) {
      __asm__("" : "+r"(finput), "+r"(scratch));
      __asm__("" : "+r"(foutput));
    }
    if constexpr (lanes == 1)
      transform_one_lane(setup, finput, foutput, scratch, direction, ordered);
    else transform_many_lanes(setup, finput, foutput, scratch, direction, ordered);
  }

  /**
  Runs a transform for which the caller gives no work array. The work array is on the stack, and as
  long as the transform. A long transform can overflow a small stack.

  The function is not inlined, so that a transform with a work array of the caller has no array on
  the stack. Even an array of one vector costs every call a frame pointer and a check of the stack
  (`___chkstk_darwin` on Apple's platforms, `__chkstk` on Windows, similar code from Ubuntu's GCC).

  The function contains its own copy of `transform_with_work()`. With a call instead, short
  transforms without a work array are slower (docs/tuning.md, "Choices that are the same on all
  CPUs"). With one lane there is a call (`call_transform()`), because GCC would compile the complex
  passes once more for this copy.

  @param setup      the setup
  @param finput     the input. It can be the same array as `foutput`.
  @param foutput    the output
  @param direction  forward or backward
  @param ordered    true if the spectrum is in the canonical order
  */
  static NEVER_INLINE(void) transform_on_stack(const Setup<L>* setup, const Scalar* finput,
                                               Scalar* foutput, Direction direction, bool ordered)
  {
    PF_STACK_ARRAY(Vec, scratch, setup->Ncvec * 2, max_fft_size / lanes * 2, Ops::stack_align);
    if constexpr (lanes == 1) call_transform(setup, finput, foutput, scratch, direction, ordered);
    else transform_with_work(setup, finput, foutput, scratch, direction, ordered);
  }
};

}  // namespace

#endif  // PFFFT_FFT_TRANSFORM_HPP
