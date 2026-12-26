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

/* rfftf1_ps with the nf passes of pass */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf1_plan_ps(int nf, const Pass* pass, const Vec* input, Vec* work1,
                                             Vec* work2, int pf)
{
  PassArrays arrays(input, work1, work2);
  for (int k = nf - 1; k >= 0; --k) {
    rfftf_pass_ps(pass[k], arrays.in, arrays.out, pf);
    arrays.swap();
  }
  return arrays.result();
}

/* rfftb1_ps with the nf passes of pass */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb1_plan_ps(int nf, const Pass* pass, const Vec* input, Vec* work1,
                                             Vec* work2, int pf)
{
  PassArrays arrays(input, work1, work2);
  int        k = 0;
  if constexpr (L::prefetch) {
    /* The first pass has a call of its own, because its flags differ. With one loop that picks the
       flags per pass, short real transforms ran 3 to 8% slower on a Core i7-8700B with Clang
       (lengths 64 to 160). Without L::prefetch the flags do not differ. */
    rfftb_pass_ps(pass[k++], arrays.in, arrays.out, first_pass_flags(pf));
    arrays.swap();
  }
  for (; k < nf; ++k) {
    rfftb_pass_ps(pass[k], arrays.in, arrays.out, pf);
    arrays.swap();
  }
  return arrays.result();
}

/* the passes first .. last-1 of the complex transforms */
template <class L>
void Fft<L>::cfft_plan_passes(int first, int last, const Pass* pass, PassArrays& arrays, int isign,
                              int pf)
{
  for (int k = first; k < last; ++k) {
    cfft_pass_ps(pass[k], arrays.in, arrays.out, isign, pf);
    arrays.swap();
  }
}

/* cfftf1_ps with the nf passes of pass */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf1_plan_ps(int nf, const Pass* pass, const Vec* input, Vec* work1,
                                             Vec* work2, int isign, int pf)
{
  PassArrays arrays(input, work1, work2);
  cfft_plan_passes(0, nf, pass, arrays, isign, pf);
  return arrays.result();
}

/* The forward complex transform of a setup that is not split, from the
   interleaved input in: the first pass (the first factor, l1 == 1) reads in
   as split_top_ps does, into x, so there is no sweep of its own that
   uninterleaves in first. The other passes then run as in cfftf1_plan_ps,
   from x, with y as the other array. Returns x or y, the one with the
   result: y if the number of passes, nf, is even. pf as for cfftf1_ps.
   in is not x; it may be y (in place, with an odd number of passes), which
   the second pass writes only after the first one has read all of in. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf_il_ps(int nf, const Pass* pass, const Vec* in, Vec* x, Vec* y,
                                          int pf)
{
  const int p = pass[0].ip, M = pass[0].ido;
  assert(in != x && pass[0].l1 == 1 && split_top_fused(p, M));
  /* This function needs only one mode, so it does not call split_top_ps, which can run all. */
  SplitTop<L>::template call_mode<SPLIT_TOP_IL>(p, M, in, x, pass[0].wa, 0, 0, 0, pf);
  PassArrays arrays(x, x, y);
  cfft_plan_passes(1, nf, pass, arrays, -1, pf);
  return arrays.result();
}

/* The backward complex transform of a setup that is not split: as
   cfftf1_plan_ps(nf, pass, input, work1, work2, +1, pf) followed by
   the INTERLEAVE2 sweep over its result, but the last pass writes its
   output interleaved. Returns work1 or work2, the one with the result. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftb_il_ps(int nf, const Pass* pass, const Vec* input, Vec* work1,
                                          Vec* work2, int pf)
{
  PassArrays arrays(input, work1, work2);
  cfft_plan_passes(0, nf - 1, pass, arrays, +1, pf);
  /* factorize_complex puts 8, 6 or 4 last */
  const Pass& last = pass[nf - 1];
  RadixList<8, 6, 4>::dispatch(last.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
    CplxPass<L, P>::backward_il(pf, last.l1, arrays.in, arrays.out);
  });
  return arrays.out;
}
