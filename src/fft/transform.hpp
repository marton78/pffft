/* A transform from its input to its output: the choice of the drivers and of the steps before
   and after them.

   Contract: The input and the output can be the same array. The work array is a third one, or
   the stack.

   Needs: the layout (pffft_layout.hpp), max_fft_size (sizes.hpp), Setup (setup.hpp), all drivers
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

  /* copies 2 * Ncvec vectors */
  static ALWAYS_INLINE(void) copy_vectors(int Ncvec, const Vec* in, Vec* out)
  {
    for (int k = 0; k < Ncvec; ++k) {
      Reg a = in[2 * k], b = in[2 * k + 1];
      out[2 * k]     = a;
      out[2 * k + 1] = b;
    }
  }

  /* The complex transforms that transform_long does not split: the forward one with cfftf_il_ps
     where that is possible, the backward one with cfftb_il_ps. Arguments and result are those of
     transform_long. */
  static NEVER_INLINE(int) transform_top_il(const Setup<L>* setup, const Vec* vinput, Vec* buff0,
                                            Vec* buff1, pffft_direction_t direction, bool ordered)
  {
    const Plan& plan    = setup->plan;
    const int   nf_odd  = setup->route.nf_odd;
    Vec*        buff[2] = {buff0, buff1};
    int         ib      = nf_odd;
    if (direction == PFFFT_FORWARD) {
      /* The passes have to end in buff[1], so that the finalize step writes buff[0]. For this the
         first pass writes buff[nf_odd]. In place with an even number of passes, this is the input.
         Then cfftf_il_ps would need a copy at the end. With the copy, short transforms (N = 48 to
         2048) were 2 to 8% slower than with uninterleave() before cfftf1_ps (Neoverse N2, EPYC 7763
         and 9V45). So uninterleave() runs in this case, and where the first pass cannot read the
         interleaved input.

         The two ways give the same bits, if the compiler contracts only within an expression
         (butterflies.hpp). */
      if (setup->route.top_il_fwd && vinput != buff[nf_odd]) {
        ib = Passes<L>::cfftf_il_ps(plan.first(), plan.end(), vinput, buff[nf_odd],
                                    buff[!nf_odd]) != buff[0];
      } else {
        Vec* tmp = buff[!nf_odd];
        uninterleave(setup->Ncvec, vinput, tmp);
        ib = Passes<L>::cfftf1_ps(plan.first(), plan.end(), tmp, buff[0], buff[1], -1) != buff[0];
      }
      cplx_finish(setup, buff[ib], buff[!ib], ordered);
      return !ib;
    }
    if (vinput == buff[ib]) ib = !ib; /* in place */
    cplx_prepare(setup, vinput, buff[ib], ordered);
    return Passes<L>::cfftb_il_ps(plan.first(), plan.end(), buff[ib], buff[0], buff[1]) != buff[0];
  }

  /* The transforms with setup->route.long_path: the split ones, and those of transform_top_il. A
     function of its own, out of line, because the driver of the other transforms has to stay small:
     that driver takes a large part of the time of a short transform.

     buff0 is the output and buff1 the work array. Returns the index of the array with the
     result. */
  static NEVER_INLINE(int) transform_long(const Setup<L>* setup, const Vec* vinput, Vec* buff0,
                                          Vec* buff1, pffft_direction_t direction, bool ordered)
  {
    const Route& route = setup->route;
    const Plan&  plan  = setup->plan;
    if (!plan.levels) return transform_top_il(setup, vinput, buff0, buff1, direction, ordered);

    /* In place, a direction whose composed transform would need a copy at the end sweeps per level
       (find_route). */
    const bool forward = direction == PFFFT_FORWARD;
    const bool composed =
        route.composed &&
        (vinput != buff0 || (forward ? route.compose_fwd_in_place : route.compose_bwd_in_place));
    int  ib      = composed ? route.nf_odd : route.nf_odd_lv;
    Vec* buff[2] = {buff0, buff1};
    if (setup->transform == PFFFT_COMPLEX)
      return split_cplx(setup, vinput, buff[ib], buff[!ib], forward, ordered, composed) != buff[0];

    if (forward) {
      /* Per level, the first sweep writes buff[ib], which must not be the input. Composed,
         rfftf_split_ps chooses the array itself. */
      if (!composed && vinput == buff[ib]) ib = !ib;
      ib = Split<L>::rfftf_split_ps(plan, plan.first(), vinput, buff[ib], buff[!ib], composed) !=
           buff[0];
      real_finish(setup, buff[ib], buff[!ib], ordered);
      return !ib;
    }
    if (composed && route.bwd_flip) ib = !ib;
    if (vinput == buff[ib]) ib = !ib; /* in place */
    real_prepare(setup, vinput, buff[ib], ordered);
    return Split<L>::rfftb_split_ps(plan, plan.first(), buff[ib], buff[!ib], composed) != buff[0];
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
      Vec* other = a;
      a          = b;
      b          = other;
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
    Vec*       out     = blocks == a ? b : a;
    const bool reorder = forward && ordered, lines = forward && setup->whole_lines();
    if (composed)
      CplxSteps<L>::split_cplx_last_composed(plan, blocks, out, setup->e, !forward, reorder, lines);
    else CplxSteps<L>::split_cplx_last(plan, blocks, out, setup->e, !forward, reorder, lines);
    return out;
  }

  /* A transform with the work array scratch, which is not NULL. There are two functions: this one
     for one lane, and transform_body_n for more. They share little. With one lane there is nothing
     to interleave and no step before or after the passes, and the reordering is a step of its
     own. */
  static ALWAYS_INLINE(void) transform_body_1(const Setup<L>* setup, const Scalar* input,
                                              Scalar* output, Vec* scratch,
                                              pffft_direction_t direction, bool ordered)
  {
    int         Ncvec   = setup->Ncvec;
    const Plan& plan    = setup->plan;
    int         nf_odd  = (plan.count & 1);
    Scalar*     buff[2] = {output, scratch};

    /* Length 1: no pass writes the output. Without the hint, GCC compiles this function a second
       time, into transform_on_stack. */
    if (__builtin_expect(plan.count == 0, 0)) {
      Scalar re = input[0], im = input[1];
      output[0] = re;
      output[1] = im;
      return;
    }

    if (setup->transform == PFFFT_COMPLEX) ordered = false; /* both orders are the same */
    int ib = (nf_odd != 0) != ordered;

    if (direction == PFFFT_FORWARD) {
      if (setup->transform == PFFFT_REAL) {
        ib = Passes<L>::rfftf1_ps(plan.first(), plan.end(), input, buff[ib], buff[!ib]) != buff[0];
      } else {
        ib = Passes<L>::cfftf1_ps(plan.first(), plan.end(), input, buff[ib], buff[!ib], -1) !=
             buff[0];
      }
      if (ordered) {
        Reorder<L>::zreorder(setup, buff[ib], buff[!ib], PFFFT_FORWARD);
        ib = !ib;
      }
    } else {
      if (input == buff[ib]) {
        ib = !ib; /* in place */
      }
      if (ordered) {
        Reorder<L>::zreorder(setup, input, buff[!ib], PFFFT_BACKWARD);
        input = buff[!ib];
      }
      if (setup->transform == PFFFT_REAL) {
        ib = Passes<L>::rfftb1_ps(plan.first(), plan.end(), input, buff[ib], buff[!ib]) != buff[0];
      } else {
        ib = Passes<L>::cfftf1_ps(plan.first(), plan.end(), input, buff[ib], buff[!ib], +1) !=
             buff[0];
      }
    }
    if (buff[ib] != output) {
      /* only possible in place */
      assert(input == output);
      copy_vectors(Ncvec, buff[ib], output);
    }
  }

  static ALWAYS_INLINE(void) transform_body_n(const Setup<L>* setup, const Scalar* finput,
                                              Scalar* foutput, Vec* scratch,
                                              pffft_direction_t direction, bool ordered)
  {
    const int   Ncvec   = setup->Ncvec;
    const Vec*  vinput  = (const Vec*) finput;
    Vec*        buff[2] = {(Vec*) foutput, scratch};
    const Plan& plan    = setup->plan;
    /* Each step reads one array and writes the other. The steps are the passes, and finalize after
       the forward passes or preprocess before the backward ones. The first step writes buff[ib],
       with ib such that the last one writes the output. (The sweep that uninterleaves the input
       comes before the first step, and writes buff[!ib].) */
    int ib = setup->route.nf_odd ? 1 : 0;

    assert(VALIGNED(finput) && VALIGNED(foutput));

    if (setup->route.long_path) {
      if constexpr (L::has_split)
        ib = transform_long(setup, vinput, buff[0], buff[1], direction, ordered);
      else ib = transform_top_il(setup, vinput, buff[0], buff[1], direction, ordered);
    } else if (direction == PFFFT_FORWARD) {
      if (L::has_real && setup->transform == PFFFT_REAL) {
        if constexpr (L::has_real) {
          ib = Passes<L>::rfftf1_ps(plan.first(), plan.end(), vinput, buff[!ib], buff[ib]) !=
               buff[0];
          real_finish(setup, buff[ib], buff[!ib], ordered);
        }
      } else {
        Vec* tmp = buff[!ib];
        uninterleave(Ncvec, vinput, tmp);
        ib = Passes<L>::cfftf1_ps(plan.first(), plan.end(), tmp, buff[ib], tmp, -1) != buff[0];
        cplx_finish(setup, buff[ib], buff[!ib], ordered);
      }
      ib = !ib;
    } else {
      if (vinput == buff[ib]) ib = !ib; /* in place */
      if (L::has_real && setup->transform == PFFFT_REAL) {
        if constexpr (L::has_real) {
          real_prepare(setup, vinput, buff[ib], ordered);
          ib =
              Passes<L>::rfftb1_ps(plan.first(), plan.end(), buff[ib], buff[0], buff[1]) != buff[0];
        }
      } else {
        cplx_prepare(setup, vinput, buff[ib], ordered);
        ib = Passes<L>::cfftf1_ps(plan.first(), plan.end(), buff[ib], buff[0], buff[1], +1) !=
             buff[0];
        for (int k = 0; k < Ncvec; ++k) {
          INTERLEAVE2(buff[ib][k * 2], buff[ib][k * 2 + 1], buff[ib][k * 2], buff[ib][k * 2 + 1]);
        }
      }
    }

    if (buff[ib] != buff[0]) {
      /* only possible in place */
      assert(finput == foutput);
      copy_vectors(Ncvec, buff[ib], buff[0]);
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

     The function has its own copy of transform_body. With a call instead, transforms without a work
     array were up to 11% slower on an M2 (f32 real 32). With one lane there is a call, because GCC
     would compile the complex passes twice. */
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
