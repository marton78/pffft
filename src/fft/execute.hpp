/* A transform from its input to its output: the choice of the drivers and of the steps before
   and after them.

   Contract: The input and the output can be the same array. The work array is a third one, or
   the stack.

   Needs: Fft, all drivers (passes.hpp, split.hpp, plan.hpp), all steps (reorder.hpp,
   finalize.hpp, finalize_reorder.hpp), the modes of SplitTop, PF_LINES (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

/* The steps around the passes, each with the reordering of an ordered transform or without it:
   finalize after the forward passes, preprocess before the backward ones. */
template <class L>
void Fft<L>::cplx_finish(const Setup* setup, const Vec* in, Vec* out, bool ordered)
{
  if (ordered) cplx_finalize_reorder(setup->Ncvec, in, out, setup->e, (setup->pf & PF_LINES) != 0);
  else cplx_finalize(setup->Ncvec, in, out, setup->e);
}
template <class L>
void Fft<L>::real_finish(const Setup* setup, const Vec* in, Vec* out, bool ordered)
{
  if (ordered) real_finalize_reorder(setup->Ncvec, in, out, setup->e, (setup->pf & PF_LINES) != 0);
  else real_finalize(setup->Ncvec, in, out, setup->e);
}
template <class L>
void Fft<L>::cplx_prepare(const Setup* setup, const Vec* in, Vec* out, bool ordered)
{
  if (ordered) cplx_reorder_preprocess(setup->Ncvec, in, out, setup->e);
  else cplx_preprocess(setup->Ncvec, in, out, setup->e);
}
template <class L>
void Fft<L>::real_prepare(const Setup* setup, const Vec* in, Vec* out, bool ordered)
{
  if (ordered) real_reorder_preprocess(setup->Ncvec, in, out, setup->e);
  else real_preprocess(setup->Ncvec, in, out, setup->e);
}

/* the interleaved input of a complex transform, for the passes; in place too */
template <class L>
void Fft<L>::uninterleave(int Ncvec, const Vec* in, Vec* out)
{
  for (int k = 0; k < Ncvec; ++k) {
    UNINTERLEAVE2(in[k * 2], in[k * 2 + 1], out[k * 2], out[k * 2 + 1]);
  }
}

/* copies 2 * Ncvec vectors */
template <class L>
void Fft<L>::copy_vectors(int Ncvec, const Vec* in, Vec* out)
{
  for (int k = 0; k < Ncvec; ++k) {
    Reg a = in[2 * k], b = in[2 * k + 1];
    out[2 * k]     = a;
    out[2 * k + 1] = b;
  }
}

/* The complex transforms that transform_long does not split: the forward one with cfftf_il_ps where
   that is possible, the backward one with cfftb_il_ps. Arguments and result are those of
   transform_long. */
template <class L>
int Fft<L>::transform_top_il(const Setup* setup, const Vec* vinput, Vec* buff0, Vec* buff1,
                             pffft_direction_t direction, bool ordered)
{
  const int nf_odd  = setup->route.nf_odd;
  Vec*      buff[2] = {buff0, buff1};
  int       ib      = nf_odd;
  if (direction == PFFFT_FORWARD) {
    /* The passes have to end in buff[1], so that the finalize step writes buff[0]. For this the
       first pass writes buff[nf_odd]. In place with an even number of passes, this is the input.
       Then cfftf_il_ps would need a copy at the end. With the copy, short transforms (N = 48 to
       2048) were 2 to 8% slower than with uninterleave() before cfftf1_plan_ps (Neoverse N2, EPYC
       7763 and 9V45). So uninterleave() runs in this case, and where the first pass cannot read the
       interleaved input.

       The two ways give the same bits, if the compiler contracts only within an expression
       (butterflies.hpp). */
    if (setup->route.top_il_fwd && vinput != buff[nf_odd]) {
      ib = cfftf_il_ps(setup, vinput, buff[nf_odd], buff[!nf_odd]) != buff[0];
    } else {
      Vec* tmp = buff[!nf_odd];
      uninterleave(setup->Ncvec, vinput, tmp);
      ib = cfftf1_plan_ps(setup, tmp, buff[0], buff[1], -1) != buff[0];
    }
    cplx_finish(setup, buff[ib], buff[!ib], ordered);
    return !ib;
  }
  if (vinput == buff[ib]) ib = !ib; /* in place */
  cplx_prepare(setup, vinput, buff[ib], ordered);
  return cfftb_il_ps(setup, buff[ib], buff[0], buff[1]) != buff[0];
}

/* The transforms with setup->route.long_path: the split ones, and those of transform_top_il. A
   function of its own, out of line, because the driver of the other transforms has to stay small:
   that driver takes a large part of the time of a short transform.

   buff0 is the output and buff1 the work array. Returns the index of the array with the result. */
template <class L>
int Fft<L>::transform_long(const Setup* setup, const Vec* vinput, Vec* buff0, Vec* buff1,
                           pffft_direction_t direction, bool ordered)
{
  const Route& route = setup->route;
  if (!route.split) return transform_top_il(setup, vinput, buff0, buff1, direction, ordered);

  /* In place, a direction whose composed transform would need a copy at the end sweeps per level
     (find_route). */
  const bool forward = direction == PFFFT_FORWARD;
  const bool composes =
      vinput != buff0 || (forward ? route.compose_fwd_in_place : route.compose_bwd_in_place);
  const Thresholds& thr     = composes ? setup->thr : setup->thr_lv;
  int               ib      = composes ? route.nf_odd : route.nf_odd_lv;
  Vec*              buff[2] = {buff0, buff1};
  if (setup->transform == PFFFT_COMPLEX)
    return split_cplx(setup, vinput, buff[ib], buff[!ib], forward, ordered, thr) != buff[0];

  const int     n    = 2 * setup->Ncvec;
  const Scalar* wa   = setup->twiddle;
  const int*    ifac = setup->factors.ifac;
  if (forward) {
    /* Per level, the first sweep writes buff[ib], which must not be the input. Composed,
       rfftf_split_ps chooses the array itself. */
    if (!thr.compose && vinput == buff[ib]) ib = !ib;
    ib = rfftf_split_ps(n, vinput, buff[ib], buff[!ib], wa, ifac, route.split, thr) != buff[0];
    real_finish(setup, buff[ib], buff[!ib], ordered);
    return !ib;
  }
  if (thr.compose && route.bwd_flip) ib = !ib;
  if (vinput == buff[ib]) ib = !ib; /* in place */
  real_prepare(setup, vinput, buff[ib], ordered);
  return rfftb_split_ps(n, buff[ib], buff[!ib], wa, ifac, route.split, thr) != buff[0];
}

/* The split complex transforms of transform_long. a and b are the output and the work array, in the
   order that needs no copy at the end if the input is a third array. Returns the one with the
   result. The steps are:
   1. The step before the passes and the first pass: in one sweep from the input to b if they can be
      fused (split_top_fused), else from the input to a, and from a to b.
   2. The transforms of the blocks. All end in a, or all in b.
   3. The last sweep, into the other array: it interleaves the blocks and does the step after the
      passes. */
template <class L>
typename Fft<L>::Vec* Fft<L>::split_cplx(const Setup* setup, const Vec* in, Vec* a, Vec* b,
                                         bool forward, bool ordered, Thresholds thr)
{
  const int     Ncvec = setup->Ncvec, levels = setup->route.split;
  const int     p = setup->factors.radix(0), M = Ncvec / p;
  const int*    ifac  = setup->factors.ifac;
  const Scalar* wa    = setup->twiddle;
  const bool    fused = split_top_fused(p, M);

  /* In place, the first sweep must not write over an input that it still has to read. So a and b
     change places if the input is in the wrong one, and the transform then ends with a copy.
     Forward: the fused sweep writes b, so the input must not be b. The other sweep, uninterleave(),
     writes a and works in place too.
     Backward: the input must not be a. The fused sweep needs a for scratch data, and the other one
     writes a. If the input is b, split_top_inplace_ps does the fused sweep. */
  if (forward ? fused && in == b : in == a) {
    Vec* other = a;
    a          = b;
    b          = other;
  }
  if (forward) {
    if (fused) split_top_ps(p, SPLIT_TOP_IL, M, in, b, wa, 0, 0, 0, setup->pf);
    else uninterleave(Ncvec, in, a);
  } else if (fused) {
    const int mode = ordered ? SPLIT_TOP_RPRE : SPLIT_TOP_PRE;
    if (in == b) split_top_inplace_ps(p, mode, M, b, a, wa, setup->e, setup->pf);
    else split_top_ps(p, mode, M, in, b, wa, setup->e, a, SplitTop<L>::chunk_bytes, setup->pf);
  } else {
    cplx_prepare(setup, in, a, ordered);
  }

  const int  isign   = forward ? -1 : +1;
  const Vec* blocks  = fused ? cfft_split_sub_ps(Ncvec, a, b, wa, ifac, isign, levels, thr)
                             : cfft_split_blocks_ps(Ncvec, a, b, wa, ifac, isign, levels, thr);
  Vec*       out     = blocks == a ? b : a;
  const bool reorder = forward && ordered, lines = forward && (setup->pf & PF_LINES);
  if (thr.compose)
    split_cplx_last_composed(Ncvec, ifac, levels, blocks, out, setup->e, !forward, reorder, lines);
  else split_cplx_last(p, M, blocks, out, setup->e, !forward, reorder, lines);
  return out;
}

/* transform_internal with the work array scratch (not NULL): with one lane,
   transform_body_1, with more, transform_body_n. They share little: one lane
   has no vectors to interleave and no finalize or preprocess step, and its
   reordering is a step of its own. */
template <class L>
void Fft<L>::transform_body_1(const Setup* setup, const Scalar* input, Scalar* output, Vec* scratch,
                              pffft_direction_t direction, bool ordered)
{
  int     Ncvec   = setup->Ncvec;
  int     nf_odd  = (setup->factors.count() & 1);
  Scalar* buff[2] = {output, scratch};

  /* length 1: no pass writes the output. Marked unlikely, or GCC compiles
     this function a second time into transform_on_stack */
  if (__builtin_expect(setup->factors.count() == 0, 0)) {
    Scalar re = input[0], im = input[1];
    output[0] = re;
    output[1] = im;
    return;
  }

  if (setup->transform == PFFFT_COMPLEX) ordered = false; /* both orders are the same */
  int ib = (nf_odd != 0) != ordered;

  if (direction == PFFFT_FORWARD) {
    if (setup->transform == PFFFT_REAL) {
      ib = rfftf1_ps(Ncvec * 2, setup->factors.count(), input, buff[ib], buff[!ib], setup->twiddle,
                     setup->factors.ifac, setup->pf) != buff[0];
    } else {
      ib = cfftf1_ps(Ncvec, input, buff[ib], buff[!ib], setup->twiddle, setup->factors.ifac, -1,
                     setup->pf) != buff[0];
    }
    if (ordered) {
      zreorder(setup, buff[ib], buff[!ib], PFFFT_FORWARD);
      ib = !ib;
    }
  } else {
    if (input == buff[ib]) {
      ib = !ib; /* may happen when finput == foutput */
    }
    if (ordered) {
      zreorder(setup, input, buff[!ib], PFFFT_BACKWARD);
      input = buff[!ib];
    }
    if (setup->transform == PFFFT_REAL) {
      ib = rfftb1_ps(Ncvec * 2, setup->factors.count(), input, buff[ib], buff[!ib], setup->twiddle,
                     setup->factors.ifac, setup->pf) != buff[0];
    } else {
      ib = cfftf1_ps(Ncvec, input, buff[ib], buff[!ib], setup->twiddle, setup->factors.ifac, +1,
                     setup->pf) != buff[0];
    }
  }
  if (buff[ib] != output) {
    /* only possible in place */
    assert(input == output);
    copy_vectors(Ncvec, buff[ib], output);
  }
}

template <class L>
void Fft<L>::transform_body_n(const Setup* setup, const Scalar* finput, Scalar* foutput,
                              Vec* scratch, pffft_direction_t direction, bool ordered)
{
  const int  Ncvec   = setup->Ncvec;
  const Vec* vinput  = (const Vec*) finput;
  Vec*       buff[2] = {(Vec*) foutput, scratch};
  /* Each step reads one array and writes the other. The steps are the passes, and finalize after
     the forward passes or preprocess before the backward ones. The first step writes buff[ib], with
     ib such that the last one writes the output. (The sweep that uninterleaves the input comes
     before the first step, and writes buff[!ib].) */
  int ib = setup->route.nf_odd ? 1 : 0;

  assert(VALIGNED(finput) && VALIGNED(foutput));

  if (setup->route.long_path) {
    if constexpr (has_split)
      ib = transform_long(setup, vinput, buff[0], buff[1], direction, ordered);
    else ib = transform_top_il(setup, vinput, buff[0], buff[1], direction, ordered);
  } else if (direction == PFFFT_FORWARD) {
    if (has_real && setup->transform == PFFFT_REAL) {
      if constexpr (has_real) {
        ib = rfftf1_plan_ps(setup, vinput, buff[!ib], buff[ib]) != buff[0];
        real_finish(setup, buff[ib], buff[!ib], ordered);
      }
    } else {
      Vec* tmp = buff[!ib];
      uninterleave(Ncvec, vinput, tmp);
      ib = cfftf1_plan_ps(setup, tmp, buff[ib], tmp, -1) != buff[0];
      cplx_finish(setup, buff[ib], buff[!ib], ordered);
    }
    ib = !ib;
  } else {
    if (vinput == buff[ib]) ib = !ib; /* in place */
    if (has_real && setup->transform == PFFFT_REAL) {
      if constexpr (has_real) {
        real_prepare(setup, vinput, buff[ib], ordered);
        ib = rfftb1_plan_ps(setup, buff[ib], buff[0], buff[1]) != buff[0];
      }
    } else {
      cplx_prepare(setup, vinput, buff[ib], ordered);
      ib = cfftf1_plan_ps(setup, buff[ib], buff[0], buff[1], +1) != buff[0];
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

template <class L>
void Fft<L>::transform_body(const Setup* setup, const Scalar* finput, Scalar* foutput, Vec* scratch,
                            pffft_direction_t direction, bool ordered)
{
  /* On x86, the prefetches of the passes compute pointers that lie outside the
     three arrays (input, output and work array), a little before the start or
     past the end. The CPU ignores such a prefetch, but C++ does not even allow
     computing the pointer. A compiler that can see the arrays may assume that
     no such pointer exists, and generate wrong code.

     The empty asm statements below prevent that. The compiler has to assume
     that they change the three pointers, so it no longer knows which arrays
     the pointers belong to.

     Without prefetches, all pointers stay inside the arrays or point just past
     the end, and no asm is needed.

     Why two statements: a single one made a loop longer with Clang, and
     three added instructions with GCC. */
  if constexpr (L::prefetch || (prefetch_code && L::wide)) {
    __asm__("" : "+r"(finput), "+r"(scratch));
    __asm__("" : "+r"(foutput));
  }
  if constexpr (lanes == 1) transform_body_1(setup, finput, foutput, scratch, direction, ordered);
  else transform_body_n(setup, finput, foutput, scratch, direction, ordered);
}

/* A transform without a work array (scratch NULL), for transform_internal
   and EightApi::transform. The work array is on the stack. The function has a
   copy of transform_body of its own (not with one lane, where GCC would compile
   the complex passes twice). It is out of line, so that the
   transform with the caller's work array allocates nothing on the stack at
   run time: the array in its frame, even of one vector, cost a call of
   ___chkstk_darwin on Apple's platforms, stack-clash probes with Ubuntu's
   GCC, __chkstk on Windows, and a frame pointer on every call. With a call of
   transform_internal here instead of the copy, the transforms without a
   work array lost up to 11% on an M2 (f32 real 32). */
template <class L>
void Fft<L>::transform_on_stack(const Setup* setup, const Scalar* finput, Scalar* foutput,
                                pffft_direction_t direction, bool ordered)
{
  PF_STACK_ARRAY(Vec, scratch, setup->Ncvec * 2, max_length / lanes * 2, Ops::stack_align);
  if constexpr (lanes == 1) call_transform(setup, finput, foutput, scratch, direction, ordered);
  else transform_body(setup, finput, foutput, scratch, direction, ordered);
}
