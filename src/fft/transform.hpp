/* A transform from its input to its output: the choice of the drivers and of the steps before
   and after them.

   Contract: The input and the output can be the same array. The work array is a third one, or
   the stack.

   Needs: the layout (layout.hpp), max_fft_size (sizes.hpp), Setup (setup.hpp), all drivers
   (passes.hpp, split.hpp), all steps (reorder.hpp, steps_complex.hpp, steps_real.hpp), the modes of
   SplitTop.

   License: see pffft_priv_impl.hpp. */

namespace {

/* A transform with the work array scratch, by a call of the one function that has the code of these
   transforms (transform_internal in api.hpp). For callers that must not have a copy of the code. */
ALWAYS_INLINE(void)
call_transform(const Setup<SimdLayout>* setup, const Scalar* input, Scalar* output,
               SimdLayout::Vec* scratch, pffft_direction_t direction, bool ordered);

/* The transforms of one layout. The functions of the API (api.hpp) call them.

   They depend on the lanes. Four lanes have all of them. Eight lanes have the complex ones, and do
   not split them. One lane (the build without SIMD) does not split either, and has simpler steps
   around the passes. */
template <class L> struct Transform
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;

  static constexpr int lanes = L::lanes;

  /* The steps around the passes, each with the reordering of an ordered transform or without it:
     finalize after the forward passes, preprocess before the backward ones. */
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

  /* the interleaved input of a complex transform, for the passes; in place too */
  static ALWAYS_INLINE(void) uninterleave(int Ncvec, const Vec* in, Vec* out)
  {
    for (int k = 0; k < Ncvec; ++k) {
      UNINTERLEAVE2(in[k * 2], in[k * 2 + 1], out[k * 2], out[k * 2 + 1]);
    }
  }

  /* Copies 2 * Ncvec vectors. For vectors of 16 bytes it reads two before it writes, so that Clang
     can copy both with one AVX register. Longer vectors get no variables: if a vector has two
     registers (double on Arm), the compilers also write such variables to the stack. */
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

  /* The drivers below take the output out and the work array work, and return the one of the two
     with the result.

     Each step reads one array and writes the other. The steps are the passes, and finalize after
     the forward passes or preprocess before the backward ones. The first step writes a. The last
     step has to write out, so a is work if the number of passes is odd. (The sweep that
     uninterleaves the input comes before the first step, and writes b.)

     In place, a is the input if the number of passes is even. Then one step has to work in place:
     - complex forward: the first pass;
     - complex backward: preprocess, or if the transform is ordered the first pass;
     - real, not ordered: finalize or preprocess.
     An ordered real transform has no such step, because the reordering and the real passes cannot
     work in place. Its first step writes b, and the result needs a copy at the end. */

  /* The complex transforms that transform_long does not split: the forward one with cfftf_il_ps
     where that is possible, the backward one with cfftb_il_ps. The result is always in out. */
  static NEVER_INLINE(Vec*) transform_top_il(const Setup<L>* setup, const Vec* in, Vec* out,
                                             Vec* work, pffft_direction_t direction, bool ordered)
  {
    const Plan& plan = setup->plan;
    Vec*        a    = setup->route.odd_passes ? work : out;
    Vec*        b    = Passes<L>::other(a, out, work);
    if (direction == PFFFT_FORWARD) {
      const Vec* passed;
      if (setup->route.top_il_fwd) {
        passed = Passes<L>::cfftf_il_ps(plan.first(), plan.end(), in, a, b);
      } else {
        uninterleave(setup->Ncvec, in, b);
        passed = Passes<L>::cfftf1_ps(plan.first(), plan.end(), b, out, work, -1);
      }
      cplx_finish(setup, passed, out, ordered);
      return out;
    }
    const Pass* first = plan.first();
    if (in == a && ordered) {
      a = b;
      cplx_prepare(setup, in, a, true);
      SplitTop<L>::first_backward_pass_in_place(first->ip, first->ido, a, first->wa, first->pf);
      ++first;
    } else {
      cplx_prepare(setup, in, a, ordered);
    }
    return Passes<L>::cfftb_il_ps(first, plan.end(), a, out, work);
  }

  /* The transforms with setup->route.long_path: the split ones, and those of transform_top_il. A
     function of its own, out of line, because the driver of the other transforms has to stay small:
     that driver takes a large part of the time of a short transform. */
  static NEVER_INLINE(Vec*) transform_long(const Setup<L>* setup, const Vec* in, Vec* out,
                                           Vec* work, pffft_direction_t direction, bool ordered)
  {
    const Route& route = setup->route;
    const Plan&  plan  = setup->plan;
    if (!plan.levels) return transform_top_il(setup, in, out, work, direction, ordered);

    /* In place, a direction whose composed transform would need a copy at the end sweeps per level
       (find_route). */
    const bool forward = direction == PFFFT_FORWARD;
    const bool composed =
        route.composed &&
        (in != out || (forward ? route.compose_fwd_in_place : route.compose_bwd_in_place));
    Vec* a = route.odd_passes != (composed && route.composed_flip) ? work : out;
    Vec* b = Passes<L>::other(a, out, work);
    if (setup->transform == PFFFT_COMPLEX)
      return split_cplx(setup, in, a, b, forward, ordered, composed);

    if (in == a) {
      a = b;
      b = out; /* the input, which is the output here */
    }
    if (forward) {
      const Vec* passed = Split<L>::rfftf_split_ps(plan, plan.first(), in, a, b, composed);
      Vec*       result = Passes<L>::other(passed, out, work);
      real_finish(setup, passed, result, ordered);
      return result;
    }
    real_prepare(setup, in, a, ordered);
    return Split<L>::rfftb_split_ps(plan, plan.first(), a, b, composed);
  }

  /* The split complex transforms of transform_long. a and b are the output and the work array, in
     the order that needs no copy at the end if the input is a third array. Returns the one with the
     result. The steps are:
     1. The step before the passes and the first pass: in one sweep from the input to b if they can
        be fused (SplitTop::fused), else from the input to a, and from a to b.
     2. The transforms of the blocks. All end in a, or all in b.
     3. The last sweep, into the other array: it interleaves the blocks and does the step after the
        passes. */
  static Vec* split_cplx(const Setup<L>* setup, const Vec* in, Vec* a, Vec* b, bool forward,
                         bool ordered, bool composed)
  {
    const Plan& plan  = setup->plan;
    const Pass* first = plan.first();
    const bool  fused = SplitTop<L>::fused(first->ip, first->ido);

    /* In place, the first sweep must not write over an input that it still has to read. So a and b
       change places if the input is in the wrong one, and the transform then ends with a copy.
       Forward: the fused sweep writes b, so the input must not be b. The other sweep,
       uninterleave(), writes a and works in place too.
       Backward: the input must not be a. The fused sweep needs a for scratch data, and the other
       one writes a. If the input is b, split_top_inplace_ps does the fused sweep. */
    if (forward ? fused && in == b : in == a) {
      Vec* tmp = a;
      a        = b;
      b        = tmp;
    }
    if (forward) {
      if (fused)
        Split<L>::split_top_ps(*first, SplitTopMode::uninterleave, in, b, nullptr, nullptr, 0);
      else uninterleave(setup->Ncvec, in, a);
    } else if (fused) {
      const SplitTopMode mode =
          ordered ? SplitTopMode::reorder_preprocess : SplitTopMode::preprocess;
      if (in == b) Split<L>::split_top_inplace_ps(*first, mode, b, a, setup->e);
      else Split<L>::split_top_ps(*first, mode, in, b, setup->e, a, SplitTop<L>::chunk_bytes);
    } else {
      cplx_prepare(setup, in, a, ordered);
    }

    const int  isign   = forward ? -1 : +1;
    const Vec* blocks  = fused ? Split<L>::cfft_split_sub_ps(plan, first, a, b, isign, composed)
                               : Split<L>::cfft_split_blocks_ps(plan, first, a, b, isign, composed);
    Vec*       result  = Passes<L>::other(blocks, a, b);
    const bool reorder = forward && ordered, lines = forward && setup->whole_lines();
    if (composed)
      CplxSteps<L>::split_cplx_last_composed(plan, blocks, result, setup->e, !forward, reorder,
                                             lines);
    else CplxSteps<L>::split_cplx_last(plan, blocks, result, setup->e, !forward, reorder, lines);
    return result;
  }

  /* A transform with a work array, which is not NULL. There are two functions: this one for one
     lane, and transform_body_n for more. They share little. With one lane there is nothing
     to interleave and no step before or after the passes, and the reordering is a step of its
     own. */
  static ALWAYS_INLINE(void) transform_body_1(const Setup<L>* setup, const Scalar* in, Scalar* out,
                                              Vec* work, pffft_direction_t direction, bool ordered)
  {
    const Plan& plan = setup->plan;

    /* Length 1: no pass writes the output. Without the hint, GCC compiles this function a second
       time, into transform_on_stack. */
    if (__builtin_expect(plan.count == 0, 0)) {
      Scalar re = in[0], im = in[1];
      out[0] = re;
      out[1] = im;
      return;
    }

    if (setup->transform == PFFFT_COMPLEX) ordered = false; /* both orders are the same */
    /* The first step writes a, as in the drivers above. The steps are the passes, and zreorder if
       the transform is ordered. In place, a can be the input. Then zreorder works in place. If the
       transform has no such step, the first pass writes b, and the transform ends with a copy. */
    Vec* a = setup->route.odd_passes != ordered ? out : work;
    Vec* b = Passes<L>::other(a, out, work);
    Vec* result;
    if (direction == PFFFT_FORWARD) {
      if (setup->transform == PFFFT_REAL)
        result = Passes<L>::rfftf1_ps(plan.first(), plan.end(), in, b, a);
      else result = Passes<L>::cfftf1_ps(plan.first(), plan.end(), in, b, a, -1);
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
      else result = Passes<L>::cfftf1_ps(plan.first(), plan.end(), in, b, a, +1);
    }
    if (result != out) {
      /* only possible in place */
      assert(in == out);
      copy_vectors(setup->Ncvec, result, out);
    }
  }

  static ALWAYS_INLINE(void) transform_body_n(const Setup<L>* setup, const Scalar* finput,
                                              Scalar* foutput, Vec* work,
                                              pffft_direction_t direction, bool ordered)
  {
    const int   Ncvec = setup->Ncvec;
    const Plan& plan  = setup->plan;
    const Vec*  in    = (const Vec*) finput;
    Vec*        out   = (Vec*) foutput;
    Vec*        a     = setup->route.odd_passes ? work : out; /* see transform_top_il */
    Vec*        result;

    assert(VALIGNED(finput) && VALIGNED(foutput));

    if (setup->route.long_path) {
      if constexpr (L::has_split) result = transform_long(setup, in, out, work, direction, ordered);
      else result = transform_top_il(setup, in, out, work, direction, ordered);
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
        passed = Passes<L>::cfftf1_ps(plan.first(), plan.end(), b, a, b, -1);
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
        result = Passes<L>::cfftf1_ps(plan.first(), plan.end(), a, out, work, +1);
        for (int k = 0; k < Ncvec; ++k) {
          INTERLEAVE2(result[k * 2], result[k * 2 + 1], result[k * 2], result[k * 2 + 1]);
        }
      }
    }

    if (result != out) {
      /* only possible in place */
      assert(in == out);
      copy_vectors(Ncvec, result, out);
    }
  }

  static ALWAYS_INLINE(void) transform_body(const Setup<L>* setup, const Scalar* finput,
                                            Scalar* foutput, Vec* scratch,
                                            pffft_direction_t direction, bool ordered)
  {
    /* On x86, the prefetches of the passes compute pointers that lie outside the
       three arrays (input, output and work array), a little before the start or
       past the end. The CPU ignores such a prefetch, but C++ does not even allow
       computing the pointer. A compiler that can see the arrays may assume that
       no such pointer exists, and generate wrong code.

       The empty asm statements below prevent that. The compiler has to assume
       that they change the three pointers, so it does not know which arrays the
       pointers belong to.

       Without prefetches, all pointers stay inside the arrays or point just past
       the end, and no asm is needed.

       There are two statements because a single one makes a loop longer with
       Clang, and three add instructions with GCC. */
    if constexpr (L::prefetch || (prefetch_code && L::wide)) {
      __asm__("" : "+r"(finput), "+r"(scratch));
      __asm__("" : "+r"(foutput));
    }
    if constexpr (lanes == 1) transform_body_1(setup, finput, foutput, scratch, direction, ordered);
    else transform_body_n(setup, finput, foutput, scratch, direction, ordered);
  }

  /* A transform for which the caller gives no work array, for transform_internal and
     EightApi::transform. The work array is on the stack.

     The function is out of line, so that a transform with a work array of the caller has no array
     in its frame. Even an array of one vector costs every call a frame pointer and a check of the
     stack: ___chkstk_darwin on Apple's platforms, __chkstk on Windows, probes with Ubuntu's GCC.

     The function has its own copy of transform_body. With a call instead, short transforms without
     a work array are slower (docs/tuning.md). With one lane there is a call, because GCC would
     compile the complex passes twice. */
  static NEVER_INLINE(void) transform_on_stack(const Setup<L>* setup, const Scalar* finput,
                                               Scalar* foutput, pffft_direction_t direction,
                                               bool ordered)
  {
    PF_STACK_ARRAY(Vec, scratch, setup->Ncvec * 2, max_fft_size / lanes * 2, Ops::stack_align);
    if constexpr (lanes == 1) call_transform(setup, finput, foutput, scratch, direction, ordered);
    else transform_body(setup, finput, foutput, scratch, direction, ordered);
  }
};

} /* namespace */
