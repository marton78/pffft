/* The pass plan of a setup, and the drivers of the transforms that are not split. The drivers
   read the plan.

   Contract: As for passes.hpp. pass_plan runs when a setup is made. cfftf_il_ps and
   cfftb_il_ps include the sweep that uninterleaves the input or interleaves the output.

   Needs: Fft, rfftf_pass_ps, rfftb_pass_ps and cfft_pass_ps (passes.hpp), split_top_fused
   (split.hpp), CplxPass and RadixList (radix.hpp), SplitTop, the flags (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

/* The plan of the passes, in the order of the factors. The drivers below read radix, l1, ido and
   the twiddles of a pass from it. A driver that computes l1 and ido, as those in passes.hpp do,
   waits 10 to 26 cycles per pass for a division. In short transforms this is a part of the time
   that counts.

   wa: the twiddles of all passes. vec_per_elem: the vectors of an element, 1 real, 2 complex. */
template <class L>
typename Fft<L>::Plan Fft<L>::pass_plan([[maybe_unused]] const Factors& factors,
                                        [[maybe_unused]] const Scalar*  wa,
                                        [[maybe_unused]] int            vec_per_elem)
{
  Plan plan;
  if constexpr (lanes != 1) {
    Pass* pass = plan.pass;
    factors.for_each_pass([&](int ip, int l1, int ido) {
      *pass++  = {wa, ip, l1, ido};
      wa      += (ip - 1) * ido * vec_per_elem;
    });
  }
  return plan;
}

/*
  The drivers of a setup that is not split. The input may be one of the two work arrays. They return
  the work array with the result, as PassArrays says.
*/

/* the passes of the real forward transform, last to first */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf1_plan_ps(const Setup* setup, const Vec* input, Vec* work1,
                                             Vec* work2)
{
  PassArrays arrays(input, work1, work2);
  for (int k = setup->factors.count() - 1; k >= 0; --k) {
    rfftf_pass_ps(setup->plan.pass[k], arrays.in, arrays.out, setup->pf);
    arrays.swap();
  }
  return arrays.result();
}

/* the passes of the real backward transform */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb1_plan_ps(const Setup* setup, const Vec* input, Vec* work1,
                                             Vec* work2)
{
  PassArrays arrays(input, work1, work2);
  const int  nf = setup->factors.count();
  int        k  = 0;
  if constexpr (L::prefetch) {
    /* The first pass has a call of its own, because its flags differ. With one loop that picks the
       flags per pass, short real transforms ran 3 to 8% slower on a Core i7-8700B with Clang
       (lengths 64 to 160). Without L::prefetch the flags do not differ. */
    rfftb_pass_ps(setup->plan.pass[k++], arrays.in, arrays.out, first_pass_flags(setup->pf));
    arrays.swap();
  }
  for (; k < nf; ++k) {
    rfftb_pass_ps(setup->plan.pass[k], arrays.in, arrays.out, setup->pf);
    arrays.swap();
  }
  return arrays.result();
}

/* the passes first .. last-1 of a complex transform */
template <class L>
void Fft<L>::cfft_plan_passes(const Setup* setup, int first, int last, PassArrays& arrays,
                              int isign)
{
  for (int k = first; k < last; ++k) {
    cfft_pass_ps(setup->plan.pass[k], arrays.in, arrays.out, isign, setup->pf);
    arrays.swap();
  }
}

/* the passes of a complex transform */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf1_plan_ps(const Setup* setup, const Vec* input, Vec* work1,
                                             Vec* work2, int isign)
{
  PassArrays arrays(input, work1, work2);
  cfft_plan_passes(setup, 0, setup->factors.count(), arrays, isign);
  return arrays.result();
}

/* The passes of the forward complex transform, from its interleaved input. The first pass
   uninterleaves the input while it reads it, as in split_top_ps, so this needs no sweep of its own.
   The passes write x and y in turn, x first. The input must not be x. It may be y: the second pass
   writes y after the first one has read all of the input. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf_il_ps(const Setup* setup, const Vec* input, Vec* x, Vec* y)
{
  const Pass& first = setup->plan.pass[0];
  assert(input != x && first.l1 == 1 && split_top_fused(first.ip, first.ido));
  /* This function needs only one mode, so it does not call split_top_ps, which can run all. */
  SplitTop<L>::template call_mode<SPLIT_TOP_IL>(first.ip, first.ido, input, x, first.wa, 0, 0, 0,
                                                setup->pf);
  PassArrays arrays(x, x, y);
  cfft_plan_passes(setup, 1, setup->factors.count(), arrays, -1);
  return arrays.result();
}

/* The passes of the backward complex transform. The last pass writes its output interleaved, so
   this needs no INTERLEAVE2 sweep over the result. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftb_il_ps(const Setup* setup, const Vec* input, Vec* work1,
                                          Vec* work2)
{
  PassArrays arrays(input, work1, work2);
  const int  last = setup->factors.count() - 1;
  cfft_plan_passes(setup, 0, last, arrays, +1);
  /* factorize_complex puts 8, 6 or 4 last */
  const Pass& pass = setup->plan.pass[last];
  RadixList<8, 6, 4>::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
    CplxPass<L, P>::backward_il(setup->pf, pass.l1, arrays.in, arrays.out);
  });
  return arrays.out;
}
