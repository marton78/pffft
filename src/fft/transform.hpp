// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// A transform from its input to its output: the choice of the drivers and of the steps before
// and after them.
//
// Contract: The input and the output can be the same array. The work array is a third one, or
// the stack.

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

// A transform with the work array scratch, by a call of the one function that has the code of these
// transforms (transform_main_lanes in api.hpp). For callers that must not have a copy of the code.
ALWAYS_INLINE(void)
call_transform(const Setup<MainLayout>* setup, const Scalar* input, Scalar* output,
               MainLayout::Vec* scratch, Direction direction, bool ordered);

// The transforms of one layout. The functions of the API (api.hpp) call them.
//
// They depend on the lanes. Four lanes have all of them. Eight lanes have the complex ones and, if
// the backend can, the real ones (L::has_real), and do not split them. One lane (the build without
// SIMD) does not split either, and has simpler steps around the passes.
template <class L> struct Transform
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  static constexpr int lanes = L::lanes;

  // The steps around the passes, each with the reordering of an ordered transform or without it:
  // finalize after the forward passes, preprocess before the backward ones.
  static ALWAYS_INLINE(void) cplx_finish(const Setup<L>* setup, const Vec* in, Vec* out,
                                         bool ordered)
  {
    if (ordered)
      CplxSteps<L>::cplx_finalize_reorder(setup->Ncvec, in, out, setup->e, setup->whole_lines());
    else CplxSteps<L>::cplx_finalize(setup->Ncvec, in, out, setup->e);
  }

  static ALWAYS_INLINE(void) real_finish(const Setup<L>* setup, const Vec* in, Vec* out,
                                         bool ordered)
  {
    if (ordered)
      RealSteps<L>::real_finalize_reorder(setup->Ncvec, in, out, setup->e, setup->whole_lines());
    else RealSteps<L>::real_finalize(setup->Ncvec, in, out, setup->e);
  }

  static ALWAYS_INLINE(void) cplx_prepare(const Setup<L>* setup, const Vec* in, Vec* out,
                                          bool ordered)
  {
    if (ordered) CplxSteps<L>::cplx_reorder_preprocess(setup->Ncvec, in, out, setup->e);
    else CplxSteps<L>::cplx_preprocess(setup->Ncvec, in, out, setup->e);
  }

  static ALWAYS_INLINE(void) real_prepare(const Setup<L>* setup, const Vec* in, Vec* out,
                                          bool ordered)
  {
    if (ordered) RealSteps<L>::real_reorder_preprocess(setup->Ncvec, in, out, setup->e);
    else RealSteps<L>::real_preprocess(setup->Ncvec, in, out, setup->e);
  }

  // the interleaved input of a complex transform, for the passes; in place too
  static ALWAYS_INLINE(void) uninterleave(int Ncvec, const Vec* in, Vec* out)
  {
    for (int k = 0; k < Ncvec; ++k) {
      UNINTERLEAVE2_AT(in, k * 2, out[k * 2], out[k * 2 + 1]);
    }
  }

  // Copies 2 * Ncvec vectors. For vectors of 16 bytes it reads two before it writes, so that Clang
  // can copy both with one AVX register. Longer vectors get no variables: if a vector has two
  // registers (double on Arm), the compilers also write such variables to the stack.
  static ALWAYS_INLINE(void) copy_vectors(int Ncvec, const Vec* in, Vec* out)
  {
    for (int k = 0; k < Ncvec; ++k) {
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

  // The drivers below take the output out and the work array work, and return the one of the two
  // with the result.
  //
  // Each step reads one array and writes the other. The steps are the passes, and finalize after
  // the forward passes or preprocess before the backward ones. The first step writes a. The last
  // step has to write out, so a is work if the number of passes is odd. (The sweep that
  // uninterleaves the input comes before the first step, and writes b.)
  //
  // In place, a is the input if the number of passes is even. Then one step has to work in place:
  // - complex forward: the first pass;
  // - complex backward: preprocess, or if the transform is ordered the first pass;
  // - real, not ordered: finalize or preprocess.
  // An ordered real transform has no such step, because the reordering and the real passes cannot
  // work in place. Its first step writes b, and the result needs a copy at the end.

  // The complex transforms that transform_long does not split: the forward one with
  // cfftf_interleaved_ps where that is possible, the backward one with cfftb_interleaved_ps. The
  // result is always in out.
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
        passed = Passes<L>::cfftf1_ps(plan.first(), plan.end(), b, out, work, PFFFT_FORWARD);
      }
      cplx_finish(setup, passed, out, ordered);
      return out;
    }
    const Pass* first = plan.first();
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

  // The transforms with setup->route.long_path: the split ones, and those of
  // transform_top_interleaved. A function of its own, out of line, because the driver of the other
  // transforms has to stay small: that driver takes a large part of the time of a short transform.
  static NEVER_INLINE(Vec*) transform_long(const Setup<L>* setup, const Vec* in, Vec* out,
                                           Vec* work, Direction direction, bool ordered)
  {
    const Route& route = setup->route;
    const Plan&  plan  = setup->plan;
    if (!plan.levels) return transform_top_interleaved(setup, in, out, work, direction, ordered);

    // An ordered real transform in place sweeps per level if only the composed one would need a
    // copy at the end (find_route).
    const bool forward = direction == PFFFT_FORWARD;
    const bool cplx    = setup->transform == PFFFT_COMPLEX;
    const bool composed =
        route.composed && (cplx || !ordered || in != out || route.compose_in_place);
    Vec* a = route.odd_passes != (composed && route.composed_flip) ? work : out;
    Vec* b = Passes<L>::other(a, out, work);
    if (cplx) return split_cplx(setup, in, a, b, direction, ordered, composed);

    // In place, a can be the input. Only real_preprocess can write over it. The passes can end in
    // out then, and real_finalize works in place.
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

  // The split complex transforms of transform_long. a and b are the output and the work array, in
  // the order in which the transform ends in the output. The input can be one of the two. Returns
  // the output. The steps are:
  // 1. The step before the passes and the first pass, in one sweep from the input to b.
  //    SplitTop can always do this: a split transform has three passes or more, so the radix of
  //    the first one is 3, 4 or 5, and its ido is a multiple of 4.
  // 2. The transforms of the blocks. All end in a, or all in b.
  // 3. The last sweep, into the other array: it interleaves the blocks and does the step after the
  //    passes.
  //
  // In place, step 1 can write over its input, except in an ordered backward transform. If that one
  // would have to, it writes a instead of b, and the first pass of each block then works in place.
  static Vec* split_cplx(const Setup<L>* setup, const Vec* in, Vec* a, Vec* b, Direction direction,
                         bool ordered, bool composed)
  {
    const Plan& plan    = setup->plan;
    const Pass* first   = plan.first();
    const bool  forward = direction == PFFFT_FORWARD;

    // the array with the output of the first pass
    Vec* top = b;
    if (forward) {
      Split<L>::split_top_ps(*first, SplitTopMode::uninterleave, in, b, nullptr, nullptr, 0);
    } else {
      const SplitTopMode mode =
          ordered ? SplitTopMode::reorder_preprocess : SplitTopMode::preprocess;
      if (in == b && ordered) top = a;
      // the sweep needs scratch data: in a, if the input is a third array
      if (in == a || in == b) Split<L>::split_top_stack_ps(*first, mode, in, top, setup->e);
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

  // A transform with a work array, which is not NULL. There are two functions: this one for one
  // lane, and transform_many_lanes for more. They share little. With one lane there is nothing
  // to interleave and no step before or after the passes, and the reordering is a step of its
  // own.
  static ALWAYS_INLINE(void) transform_one_lane(const Setup<L>* setup, const Scalar* in,
                                                Scalar* out, Vec* work, Direction direction,
                                                bool ordered)
  {
    const Plan& plan = setup->plan;

    // Length 1: no pass writes the output. Without the hint, GCC compiles this function a second
    // time, into transform_on_stack.
    if (__builtin_expect(plan.count == 0, 0)) {
      Scalar re = in[0], im = in[1];
      out[0] = re;
      out[1] = im;
      return;
    }

    if (setup->transform == PFFFT_COMPLEX) ordered = false;  // both orders are the same
    // The first step writes a, as in the drivers above. The steps are the passes, and zreorder if
    // the transform is ordered. In place, a can be the input. Then zreorder works in place. If the
    // transform has no such step, the first pass writes b, and the transform ends with a copy.
    Vec* a = setup->route.odd_passes != ordered ? out : work;
    Vec* b = Passes<L>::other(a, out, work);
    Vec* result;
    if (direction == PFFFT_FORWARD) {
      if (setup->transform == PFFFT_REAL)
        result = Passes<L>::rfftf1_ps(plan.first(), plan.end(), in, b, a);
      else result = Passes<L>::cfftf1_ps(plan.first(), plan.end(), in, b, a, PFFFT_FORWARD);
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
      else result = Passes<L>::cfftf1_ps(plan.first(), plan.end(), in, b, a, PFFFT_BACKWARD);
    }
    if (result != out) {
      // only possible in place
      assert(in == out);
      copy_vectors(setup->Ncvec, result, out);
    }
  }

  static ALWAYS_INLINE(void) transform_many_lanes(const Setup<L>* setup, const Scalar* finput,
                                                  Scalar* foutput, Vec* work, Direction direction,
                                                  bool ordered)
  {
    const int   Ncvec = setup->Ncvec;
    const Plan& plan  = setup->plan;
    const Vec*  in    = as_vectors<L>(finput);
    Vec*        out   = as_vectors<L>(foutput);
    Vec*        a     = setup->route.odd_passes ? work : out;  // see transform_top_interleaved
    Vec*        result;

    assert(VALIGNED(finput) && VALIGNED(foutput));

    if (setup->route.long_path) {
      if constexpr (L::has_split) result = transform_long(setup, in, out, work, direction, ordered);
      else result = transform_top_interleaved(setup, in, out, work, direction, ordered);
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
        passed = Passes<L>::cfftf1_ps(plan.first(), plan.end(), b, a, b, PFFFT_FORWARD);
        result = Passes<L>::other(passed, out, work);
        cplx_finish(setup, passed, result, ordered);
      }
    } else {
      if (L::has_real && setup->transform == PFFFT_REAL) {
        if constexpr (L::has_real) {
          if (in == a && ordered) a = work;
          real_prepare(setup, in, a, ordered);
          result = Passes<L>::rfftb1_ps(plan.first(), plan.end(), a, out, work);
        }
      } else {
        cplx_prepare(setup, in, a, ordered);
        result = Passes<L>::cfftf1_ps(plan.first(), plan.end(), a, out, work, PFFFT_BACKWARD);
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

  static ALWAYS_INLINE(void) transform_with_work(const Setup<L>* setup, const Scalar* finput,
                                                 Scalar* foutput, Vec* scratch, Direction direction,
                                                 bool ordered)
  {
    // On x86, the prefetches of the passes compute pointers that lie outside the
    // three arrays (input, output and work array), a little before the start or
    // past the end. The CPU ignores such a prefetch, but C++ does not even allow
    // computing the pointer. A compiler that can see the arrays may assume that
    // no such pointer exists, and generate wrong code.
    //
    // The empty asm statements below prevent that. The compiler has to assume
    // that they change the three pointers, so it does not know which arrays the
    // pointers belong to.
    //
    // Without prefetches, all pointers stay inside the arrays or point just past
    // the end, and no asm is needed.
    //
    // There are two statements because a single one makes a loop longer with
    // Clang, and three add instructions with GCC.
    if constexpr (L::prefetch || (prefetch_code && L::has_wide)) {
      __asm__("" : "+r"(finput), "+r"(scratch));
      __asm__("" : "+r"(foutput));
    }
    if constexpr (lanes == 1)
      transform_one_lane(setup, finput, foutput, scratch, direction, ordered);
    else transform_many_lanes(setup, finput, foutput, scratch, direction, ordered);
  }

  // A transform for which the caller gives no work array, for Api::transform.
  // The work array is on the stack.
  //
  // The function is out of line, so that a transform with a work array of the caller has no array
  // in its frame. Even an array of one vector costs every call a frame pointer and a check of the
  // stack: ___chkstk_darwin on Apple's platforms, __chkstk on Windows, probes with Ubuntu's GCC.
  //
  // The function has its own copy of transform_with_work. With a call instead, short transforms
  // without a work array are slower (docs/tuning.md). With one lane there is a call, because GCC
  // would compile the complex passes twice.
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
