/* A transform from its input to its output: the choice of the drivers and of the steps before
   and after them.

   Contract: The input and the output can be the same array. The work array is a third one, or
   the stack.

   Needs: Fft, all drivers (passes.hpp, split.hpp, plan.hpp), all steps (reorder.hpp,
   finalize.hpp, finalize_reorder.hpp), the modes of SplitTop, PF_LINES (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

/* The complex transforms of transform_long that are not split:
   the forward one with cfftf_il_ps where it can, the backward one with
   cfftb_il_ps. Arguments and result as for transform_long. */
template <class L>
int Fft<L>::transform_top_il(const Setup* setup, const Vec* vinput, Vec* buff0, Vec* buff1, int ib,
                             pffft_direction_t direction, int ordered)
{
  int  k, Ncvec = setup->Ncvec, nf_odd = setup->route.nf_odd;
  Vec* buff[2];
  buff[0] = buff0;
  buff[1] = buff1;
  if (direction == PFFFT_FORWARD) {
    /* the result of the passes must end in buff[1], for the finalize to
       write buff[0]: the first pass writes buff[nf_odd]. In place with an
       even number of passes, that is the input; then, and where the first
       pass cannot read the interleaved input, the sweep and cfftf1_plan_ps. In
       place, cfftf_il_ps would need a copy at the end, which made short
       transforms (N = 48 to 2048) 2 to 8% slower than the sweep on
       Neoverse N2 and EPYC 7763 and 9V45. The two give the same bits in
       place and out of place, as tested with gcc, clang and MSVC; under
       -ffp-contract=fast they may round differently, as the split
       transforms already may. */
    if (setup->route.top_il_fwd && vinput != buff[nf_odd]) {
      ib = (cfftf_il_ps(setup->factors.count(), setup->plan.pass, vinput, buff[nf_odd],
                        buff[!nf_odd], setup->pf) == buff[0]
                ? 0
                : 1);
    } else {
      Vec* tmp = buff[!nf_odd];
      for (k = 0; k < Ncvec; ++k) {
        UNINTERLEAVE2(vinput[k * 2], vinput[k * 2 + 1], tmp[k * 2], tmp[k * 2 + 1]);
      }
      ib = (cfftf1_plan_ps(setup->factors.count(), setup->plan.pass, tmp, buff[0], buff[1], -1,
                           setup->pf) == buff[0]
                ? 0
                : 1);
    }
    if (ordered) cplx_finalize_reorder(Ncvec, buff[ib], buff[!ib], setup->e, setup->pf & PF_LINES);
    else cplx_finalize(Ncvec, buff[ib], buff[!ib], setup->e);
    return !ib;
  }
  if (vinput == buff[ib]) {
    ib = !ib; /* may happen when finput == foutput */
  }
  if (ordered) cplx_reorder_preprocess(Ncvec, vinput, buff[ib], setup->e);
  else cplx_preprocess(Ncvec, vinput, buff[ib], setup->e);
  return cfftb_il_ps(setup->factors.count(), setup->plan.pass, buff[ib], buff[0], buff[1],
                     setup->pf) == buff[0]
             ? 0
             : 1;
}

/* The transforms of setup->route.long_path of transform_internal: the split
   ones (setup->route.split) and those of transform_top_il. Out of line, so that
   the driver of all other transforms stays as small as it was before them:
   that path is a large part of the cost of short transforms. buff0 is the
   output, buff1 the work array; ib as in transform_internal. Returns
   the index of the array that holds the result. */
template <class L>
int Fft<L>::transform_long(const Setup* setup, const Vec* vinput, Vec* buff0, Vec* buff1, int ib,
                           pffft_direction_t direction, int ordered)
{
  int               k, Ncvec = setup->Ncvec, nf_odd = setup->route.nf_odd;
  Vec*              buff[2];
  const Thresholds* thr = &setup->thr;
  if (!setup->route.split)
    return transform_top_il(setup, vinput, buff0, buff1, ib, direction, ordered);
  buff[0] = buff0;
  buff[1] = buff1;
  /* in place (buff0 is the output), a direction whose composed transform
     would need the copy at the end sweeps per level (find_route) */
  if (vinput == buff0 && !(direction == PFFFT_FORWARD ? setup->route.compose_fwd_in_place
                                                      : setup->route.compose_bwd_in_place))
  {
    thr    = &setup->thr_lv;
    nf_odd = setup->route.nf_odd_lv;
  }
  if (direction == PFFFT_FORWARD) {
    ib = !ib;
    if (setup->transform == PFFFT_REAL) {
      /* as rfftf1_ps, the result is in buff[!ib] if nf_odd */
      Vec *a = buff[!ib], *b = buff[ib];
      /* in place: the copy at the end may be needed (composed, rfftf_split_ps
         picks the arrays) */
      if (!thr->compose && vinput == a) {
        a = b;
        b = buff[!ib];
      }
      ib = (rfftf_split_ps(Ncvec * 2, vinput, a, b, setup->twiddle, setup->factors.ifac,
                           setup->route.split, *thr) == buff[0]
                ? 0
                : 1);
      if (ordered)
        real_finalize_reorder(Ncvec, buff[ib], buff[!ib], setup->e, setup->pf & PF_LINES);
      else real_finalize(Ncvec, buff[ib], buff[!ib], setup->e);
    } else {
      /* the result is where the uninterleave writes if nf_odd is 0 */
      Vec *a = buff[nf_odd], *b = buff[!nf_odd], *res;
      int  p = setup->factors.radix(0);
      if (split_top_fused(p, Ncvec / p)) {
        if (vinput == b) {
          b = a;
          a = buff[!nf_odd];
        } /* in place: the copy at the end is needed */
        split_top_ps(p, SPLIT_TOP_IL, Ncvec / p, vinput, b, setup->twiddle, 0, 0, 0,
                     setup->pf & pass_flags);
        res = cfft_split_sub_ps(Ncvec, a, b, setup->twiddle, setup->factors.ifac, -1,
                                setup->route.split, *thr);
      } else {
        for (k = 0; k < Ncvec; ++k) {
          UNINTERLEAVE2(vinput[k * 2], vinput[k * 2 + 1], a[k * 2], a[k * 2 + 1]);
        }
        res = cfft_split_blocks_ps(Ncvec, a, b, setup->twiddle, setup->factors.ifac, -1,
                                   setup->route.split, *thr);
      }
      if (thr->compose && setup->route.split >= 2) /* always 2 or more where composed */
        split_cplx_last_composed(Ncvec, setup->factors.ifac, setup->route.split, res,
                                 res == a ? b : a, setup->e, 0, ordered, setup->pf & PF_LINES);
      else
        split_cplx_last(setup->factors.radix(0), Ncvec / setup->factors.radix(0), res,
                        res == a ? b : a, setup->e, 0, ordered, setup->pf & PF_LINES);
      ib = (res == buff[0]); /* the other one */
    }
    if (setup->transform == PFFFT_REAL) ib = !ib;
  } else {
    if (setup->transform == PFFFT_REAL && thr->compose && setup->route.bwd_flip) ib = !ib;
    if (vinput == buff[ib]) {
      ib = !ib; /* may happen when finput == foutput */
    }
    if (setup->transform == PFFFT_REAL) {
      if (ordered) real_reorder_preprocess(Ncvec, vinput, buff[ib], setup->e);
      else real_preprocess(Ncvec, vinput, buff[ib], setup->e);
      ib = (rfftb_split_ps(Ncvec * 2, buff[ib], buff[!ib], setup->twiddle, setup->factors.ifac,
                           setup->route.split, *thr) == buff[0]
                ? 0
                : 1);
    } else {
      /* the result is where the preprocess writes if nf_odd is 0 */
      Vec *a = buff[nf_odd], *b = buff[!nf_odd], *res;
      int  p = setup->factors.radix(0);
      if (split_top_fused(p, Ncvec / p)) {
        int mode = ordered ? SPLIT_TOP_RPRE : SPLIT_TOP_PRE;
        if (vinput != a && vinput != b) {
          split_top_ps(p, mode, Ncvec / p, vinput, b, setup->twiddle, setup->e, a,
                       SplitTop<L>::chunk_bytes, setup->pf & pass_flags);
        } else {
          if (vinput == a) {
            a = b;
            b = buff[nf_odd];
          } /* b is vinput */
          split_top_inplace_ps(p, mode, Ncvec / p, b, a, setup->twiddle, setup->e,
                               setup->pf & pass_flags);
        }
        res = cfft_split_sub_ps(Ncvec, a, b, setup->twiddle, setup->factors.ifac, +1,
                                setup->route.split, *thr);
      } else {
        if (vinput == a) {
          a = b;
          b = buff[nf_odd];
        } /* in place: the copy at the end is needed */
        if (ordered) cplx_reorder_preprocess(Ncvec, vinput, a, setup->e);
        else cplx_preprocess(Ncvec, vinput, a, setup->e);
        res = cfft_split_blocks_ps(Ncvec, a, b, setup->twiddle, setup->factors.ifac, +1,
                                   setup->route.split, *thr);
      }
      if (thr->compose && setup->route.split >= 2) /* always 2 or more where composed */
        split_cplx_last_composed(Ncvec, setup->factors.ifac, setup->route.split, res,
                                 res == a ? b : a, setup->e, 1, 0, 0);
      else
        split_cplx_last(setup->factors.radix(0), Ncvec / setup->factors.radix(0), res,
                        res == a ? b : a, setup->e, 1, 0, 0);
      ib = (res == buff[0]); /* the other one */
    }
  }
  return ib;
}

/* transform_internal with the work array scratch (not NULL): with one lane,
   transform_body_1, with more, transform_body_n. They share little: one lane
   has no vectors to interleave and no finalize or preprocess step, and its
   reordering is a step of its own. */
template <class L>
void Fft<L>::transform_body_1(const Setup* setup, const Scalar* input, Scalar* output, Vec* scratch,
                              pffft_direction_t direction, int ordered)
{
  int     Ncvec  = setup->Ncvec;
  int     nf_odd = (setup->factors.count() & 1);
  Scalar* buff[2];
  int     ib;
  buff[0] = output;
  buff[1] = scratch;

  /* length 1: no pass writes the output. Marked unlikely, or GCC compiles
     this function a second time into transform_on_stack */
  if (__builtin_expect(setup->factors.count() == 0, 0)) {
    Scalar re = input[0], im = input[1];
    output[0] = re;
    output[1] = im;
    return;
  }

  if (setup->transform == PFFFT_COMPLEX) ordered = 0; /* it is always ordered. */
  ib = (nf_odd ^ ordered ? 1 : 0);

  if (direction == PFFFT_FORWARD) {
    if (setup->transform == PFFFT_REAL) {
      ib = (rfftf1_ps(Ncvec * 2, input, buff[ib], buff[!ib], setup->twiddle, setup->factors.ifac,
                      setup->pf) == buff[0]
                ? 0
                : 1);
    } else {
      ib = (cfftf1_ps(Ncvec, input, buff[ib], buff[!ib], setup->twiddle, setup->factors.ifac, -1,
                      setup->pf) == buff[0]
                ? 0
                : 1);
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
      ib = (rfftb1_ps(Ncvec * 2, input, buff[ib], buff[!ib], setup->twiddle, setup->factors.ifac,
                      setup->pf) == buff[0]
                ? 0
                : 1);
    } else {
      ib = (cfftf1_ps(Ncvec, input, buff[ib], buff[!ib], setup->twiddle, setup->factors.ifac, +1,
                      setup->pf) == buff[0]
                ? 0
                : 1);
    }
  }
  if (buff[ib] != output) {
    int k;
    /* extra copy required -- this situation should happens only when finput == foutput */
    assert(input == output);
    for (k = 0; k < Ncvec; ++k) {
      Scalar a = buff[ib][2 * k], b = buff[ib][2 * k + 1];
      output[2 * k]     = a;
      output[2 * k + 1] = b;
    }
    ib = !ib;
  }
  assert(buff[ib] == output);
}

template <class L>
void Fft<L>::transform_body_n(const Setup* setup, const Scalar* finput, Scalar* foutput,
                              Vec* scratch, pffft_direction_t direction, int ordered)
{
  int        k, Ncvec = setup->Ncvec;
  int        nf_odd  = setup->route.nf_odd;
  const Vec* vinput  = (const Vec*) finput;
  Vec*       voutput = (Vec*) foutput;
  Vec*       buff[2];
  /* the reordering of the ordered transforms is fused with the step next to
     it, so it takes no step of its own */
  int ib = (nf_odd ? 1 : 0);

  buff[0] = voutput;
  buff[1] = scratch;
  assert(VALIGNED(finput) && VALIGNED(foutput));

  /* assert(finput != foutput); */
  if (setup->route.long_path) {
    if constexpr (has_split)
      ib = transform_long(setup, vinput, buff[0], buff[1], ib, direction, ordered);
    else ib = transform_top_il(setup, vinput, buff[0], buff[1], ib, direction, ordered);
  } else if (direction == PFFFT_FORWARD) {
    ib = !ib;
    if (has_real && setup->transform == PFFFT_REAL) {
      if constexpr (has_real) {
        ib = (rfftf1_plan_ps(setup->factors.count(), setup->plan.pass, vinput, buff[ib], buff[!ib],
                             setup->pf) == buff[0]
                  ? 0
                  : 1);
        if (ordered)
          real_finalize_reorder(Ncvec, buff[ib], buff[!ib], setup->e, setup->pf & PF_LINES);
        else real_finalize(Ncvec, buff[ib], buff[!ib], setup->e);
        ib = !ib;
      }
    } else {
      Vec* tmp = buff[ib];
      for (k = 0; k < Ncvec; ++k) {
        UNINTERLEAVE2(vinput[k * 2], vinput[k * 2 + 1], tmp[k * 2], tmp[k * 2 + 1]);
      }
      ib = (cfftf1_plan_ps(setup->factors.count(), setup->plan.pass, buff[ib], buff[!ib], buff[ib],
                           -1, setup->pf) == buff[0]
                ? 0
                : 1);
      if (ordered)
        cplx_finalize_reorder(Ncvec, buff[ib], buff[!ib], setup->e, setup->pf & PF_LINES);
      else cplx_finalize(Ncvec, buff[ib], buff[!ib], setup->e);
      ib = !ib;
    }
  } else {
    if (vinput == buff[ib]) {
      ib = !ib; /* may happen when finput == foutput */
    }
    if (has_real && setup->transform == PFFFT_REAL) {
      if constexpr (has_real) {
        if (ordered) real_reorder_preprocess(Ncvec, vinput, buff[ib], setup->e);
        else real_preprocess(Ncvec, vinput, buff[ib], setup->e);
        ib = (rfftb1_plan_ps(setup->factors.count(), setup->plan.pass, buff[ib], buff[0], buff[1],
                             setup->pf) == buff[0]
                  ? 0
                  : 1);
      }
    } else {
      if (ordered) cplx_reorder_preprocess(Ncvec, vinput, buff[ib], setup->e);
      else cplx_preprocess(Ncvec, vinput, buff[ib], setup->e);
      ib = (cfftf1_plan_ps(setup->factors.count(), setup->plan.pass, buff[ib], buff[0], buff[1], +1,
                           setup->pf) == buff[0]
                ? 0
                : 1);
      for (k = 0; k < Ncvec; ++k) {
        INTERLEAVE2(buff[ib][k * 2], buff[ib][k * 2 + 1], buff[ib][k * 2], buff[ib][k * 2 + 1]);
      }
    }
  }

  if (buff[ib] != voutput) {
    /* extra copy required -- this situation should only happen when finput == foutput */
    assert(finput == foutput);
    for (k = 0; k < Ncvec; ++k) {
      Reg a = buff[ib][2 * k], b = buff[ib][2 * k + 1];
      voutput[2 * k]     = a;
      voutput[2 * k + 1] = b;
    }
    ib = !ib;
  }
  assert(buff[ib] == voutput);
}

template <class L>
void Fft<L>::transform_body(const Setup* setup, const Scalar* finput, Scalar* foutput, Vec* scratch,
                            pffft_direction_t direction, int ordered)
{
  /* Some passes compute pointers that lie outside the three arrays (input,
     output and work array):
     - Prefetches point a little before the start or past the end.
     - Real4, Real5, real_preprocess and real_reorder_preprocess count from
       an address before the start.
     - SPLIT_REAL_WALK steps past the end after its last block.
     The passes never read or write through these pointers, but C++ does not
     even allow computing them. A compiler that can see the arrays may assume
     that no such pointer exists, and generate wrong code.

     The empty asm statements below prevent that. The compiler has to assume
     that they change the three pointers, so it no longer knows which arrays
     the pointers belong to.

     Pointers that always stay inside the arrays would need no asm, but they
     made the loops of some passes longer.

     The asm does not help in one case: on a 32-bit target, if the array lies
     near address 0, the start address in Real5 can wrap around below 0.

     Why two statements: a single one made a loop longer with Clang, and
     three added instructions with GCC. */
  __asm__("" : "+r"(finput), "+r"(scratch));
  __asm__("" : "+r"(foutput));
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
   gcc, __chkstk with MSVC, and a frame pointer on every call. With a call of
   transform_internal here instead of the copy, the transforms without a
   work array lost up to 11% on an M2 (f32 real 32). */
template <class L>
void Fft<L>::transform_on_stack(const Setup* setup, const Scalar* finput, Scalar* foutput,
                                pffft_direction_t direction, int ordered)
{
  PF_STACK_ARRAY(Vec, scratch, setup->Ncvec * 2, max_length / lanes * 2, Ops::stack_align);
  if constexpr (lanes == 1) call_transform(setup, finput, foutput, scratch, direction, ordered);
  else transform_body(setup, finput, foutput, scratch, direction, ordered);
}
