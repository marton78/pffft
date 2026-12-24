/* whether split_top_ps does the first pass of a split complex transform with
   p = ifac[2] of n = p*M (else the sweep and cfft_pass_ps do) */
template <class L>
int Fft<L>::split_top_fused(int p, int M)
{
  return SplitTop<L>::has_radix(p) && M % 4 == 0;
}

/* mode SPLIT_TOP_IL is the forward transform (tmp unused), the others are
   backward: they preprocess chunk bytes of each block at a time into tmp
   (p*chunk bytes, or 2*p*M vectors), which is neither in nor ch */
template <class L>
void Fft<L>::split_top_ps(int p, int mode, int M, const Vec* in, Vec* ch, const Scalar* wa,
                          const Vec* e, Vec* tmp, size_t chunk, int pf)
{
  assert(split_top_fused(p, M) && in != ch);
  SplitTop<L>::call(p, mode, M, in, ch, wa, e, tmp, chunk, pf);
}

/* split_top_ps in place, for the backward transform: there is no third array
   for the chunks, so the pass reads a copy of x, made in y, with the chunks on
   the stack, and writes x. It so computes as out of place (a compiler may
   contract a*b + c into an FMA in one code path and not in another, and then
   the results would differ in place). Out of line, so that the stack array is
   not in the frame of every transform (a probe per call, which cost the
   shortest transforms on x86 up to 19%). */
template <class L>
void Fft<L>::split_top_inplace_ps(int p, int mode, int M, Vec* x, Vec* y, const Scalar* wa,
                                  const Vec* e, int pf)
{
  alignas(Ops::stack_align) Vec stk[SplitTop<L>::stack_bytes / sizeof(Vec)];
  size_t                        k;
  for (k = 0; k < 2 * (size_t) p * M; ++k) y[k] = x[k];
  split_top_ps(p, mode, M, y, x, wa, e, stk, SplitTop<L>::stack_bytes / SplitTop<L>::max_radix, pf);
}

/*
  The pass plan of a setup that is not split: for each pass, its radix, l1,
  ido and twiddles, stored by new_setup (pass_plan) in the order of the
  factors, ifac[2] first. The drivers below read them instead of dividing
  per pass, as rfftf1_ps, rfftb1_ps and cfftf1_ps do (l1 = l2/ip and
  ido = n/l2, a division of some 10 to 26 cycles on the way to the
  addresses of each pass). The real forward transform runs the factors last
  to first, the backward one and the complex ones first to last; both real
  directions take the same twiddles per factor (the forward offsets count
  down from n-1, and the passes' twiddles add up to n-1).
*/
/* the passes of the transform of length n (in vectors: n complex ones if
   cplx, else n real ones) with factors ifac and twiddles wa */
template <class L>
void Fft<L>::pass_plan(int n, const int* ifac, const Scalar* wa, int cplx, Pass* pass)
{
  int k, nf = ifac[1], l1 = 1, iw = 0;
  for (k = 0; k < nf; ++k) {
    int ip = ifac[k + 2], ido = n / (ip * l1);
    pass[k].wa   = wa + iw;
    pass[k].ip   = ip;
    pass[k].l1   = l1;
    pass[k].ido  = ido;
    iw          += (ip - 1) * ido * (cplx ? 2 : 1);
    l1          *= ip;
  }
}

/* rfftf1_ps with the nf passes of pass */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf1_plan_ps(int nf, const Pass* pass, const Vec* input_readonly,
                                             Vec* work1, Vec* work2, int pf_mask)
{
  Vec*      in  = (Vec*) input_readonly;
  Vec*      out = (in == work2 ? work1 : work2);
  int       k;
  const int pf = pf_mask & pass_flags; /* the same for every pass */
  (void) pf;
  assert(in != out && work1 != work2);
  for (k = nf - 1; k >= 0; --k) {
    rfftf_pass_ps(pass[k].ip, pass[k].ido, pass[k].l1, in, out, pass[k].wa, pf);
    if (out == work2) {
      out = work1;
      in  = work2;
    } else {
      out = work2;
      in  = work1;
    }
  }
  return in;
}

/* the passes first .. last (0 to nf-1) of rfftb1_plan_ps, all with the
   prefetching pf */
template <class L>
void Fft<L>::rfftb1_plan_passes(int first, int last, const Pass* pass, int pf, Vec** in, Vec** out,
                                Vec* work1, Vec* work2)
{
  int k;
  for (k = first; k <= last; k++) {
    rfftb_pass_ps(pass[k].ip, pass[k].ido, pass[k].l1, *in, *out, pass[k].wa, pf);
    if (*out == work2) {
      *out = work1;
      *in  = work2;
    } else {
      *out = work2;
      *in  = work1;
    }
  }
}

/* rfftb1_ps with the nf passes of pass */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb1_plan_ps(int nf, const Pass* pass, const Vec* input_readonly,
                                             Vec* work1, Vec* work2, int pf_mask)
{
  Vec*      in  = (Vec*) input_readonly;
  Vec*      out = (in == work2 ? work1 : work2);
  const int pf  = pf_mask & pass_flags;
  /* as in rfftb1_ps */
  const int pf_first = (pf_mask & PF_FIRST ? PF_ALL : 0) | (pf_mask & PF_LINES);
  (void) pf;
  (void) pf_first;
  assert(in != out);
  if constexpr (L::prefetch) {
    /* the first pass on its own, as in rfftb1_ps */
    rfftb1_plan_passes(0, 0, pass, pf_first, &in, &out, work1, work2);
    rfftb1_plan_passes(1, nf - 1, pass, pf, &in, &out, work1, work2);
  } else {
    rfftb1_plan_passes(0, nf - 1, pass, pf, &in, &out, work1, work2);
  }
  return in;
}

/* the complex passes K1 to KL of pass (0 to nf-1: all of them), with the
   caller's in, out, work1, work2, k, isign and pf by name. A macro, as the
   loop that cfftf1_ps and cfftf_il_ps shared before the plan was: with an
   always-inline function that both called, gcc for AVX-512 had made the
   loop of cfftf1_ps (f64) one instruction longer. */
#define CFFT_PLAN_PASSES(K1, KL)                                                       \
  for (k = K1; k <= KL; k++) {                                                         \
    cfft_pass_ps(pass[k].ip, pass[k].ido, pass[k].l1, in, out, pass[k].wa, isign, pf); \
    if (out == work2) {                                                                \
      out = work1;                                                                     \
      in  = work2;                                                                     \
    } else {                                                                           \
      out = work2;                                                                     \
      in  = work1;                                                                     \
    }                                                                                  \
  }

/* cfftf1_ps with the nf passes of pass */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf1_plan_ps(int nf, const Pass* pass, const Vec* input_readonly,
                                             Vec* work1, Vec* work2, int isign, int pf_mask)
{
  Vec*      in  = (Vec*) input_readonly;
  Vec*      out = (in == work2 ? work1 : work2);
  int       k;
  const int pf = pf_mask & pass_flags; /* the same for every pass */
  (void) pf;
  assert(in != out && work1 != work2);
  CFFT_PLAN_PASSES(0, nf - 1);
  return in;
}

/* The forward complex transform of a setup that is not split, from the
   interleaved input in: the first pass (radix p = ifac[2], l1 == 1) reads in
   as split_top_ps does, into x, so there is no sweep of its own that
   uninterleaves in first. The other passes then run as in cfftf1_plan_ps,
   from x, with y as the other array. Returns x or y, the one with the
   result: y if the number of passes, nf, is even. pf_mask as for cfftf1_ps.
   in is not x; it may be y (in place, with an odd number of passes), which
   the second pass writes only after the first one has read all of in. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf_il_ps(int nf, const Pass* pass, const Vec* in, Vec* x, Vec* y,
                                          int pf_mask)
{
  int       p = pass[0].ip, M = pass[0].ido, k;
  const int isign = -1, pf = pf_mask & pass_flags;
  Vec *     work1 = x, *work2 = y, *out = y;
  assert(in != x && x != y && pass[0].l1 == 1 && split_top_fused(p, M));
  /* not split_top_ps: a call of it here changed the code that compilers made
     of its other modes; nor call(), with which gcc lays out this function
     differently */
  SplitTop<L>::call_il(p, M, in, x, pass[0].wa, pf);
  in = x;
  CFFT_PLAN_PASSES(1, nf - 1);
  return (Vec*) in;
}

/* The backward complex transform of a setup that is not split: as
   cfftf1_plan_ps(nf, pass, input, work1, work2, +1, pf_mask) followed by
   the INTERLEAVE2 sweep over its result, but the last pass writes its
   output interleaved. Returns work1 or work2, the one with the result. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftb_il_ps(int nf, const Pass* pass, const Vec* input, Vec* work1,
                                          Vec* work2, int pf_mask)
{
  const Vec* in  = input;
  Vec*       out = (in == work2 ? work1 : work2);
  int        k, last;
  const int  isign = +1, pf = pf_mask & pass_flags;
  assert(in != out && work1 != work2);
  CFFT_PLAN_PASSES(0, nf - 2);
  last = pass[nf - 1].ip;
  if (last == 8) Cplx8<L>::passb8_il(pass[nf - 1].l1, in, out, pf);
  else if (last == 6) Cplx6<L>::passb6_il(pass[nf - 1].l1, in, out, pf);
  else {
    assert(last == 4); /* factorize_complex puts 8, 6 or 4 last */
    Cplx4<L>::passb4_il(pass[nf - 1].l1, in, out, pf);
  }
  return out;
}

#undef CFFT_PLAN_PASSES
