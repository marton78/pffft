/* The passes of a transform: the plan, and the drivers that run a range of the plan.

   Contract: pass_plan runs when a setup is made. The input of a driver may be one of the work
   arrays. The passes write work1 and work2 in turn, and the drivers return the one with the result
   (PassArrays). cfftf_il_ps and cfftb_il_ps include the sweep that uninterleaves the input or
   interleaves the output.

   Needs: Fft, the templates of the passes, PassRadices and RadixList (radix.hpp), SplitTop,
   split_levels and split_top_fused (split.hpp), the flags (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

/* the flags of a pass that gets an array of `bytes` */
template <class L>
int Fft<L>::pf_flags(size_t bytes, const Thresholds& t)
{
  int f = 0;
  if (L::prefetch) f |= (bytes >= t.pf_min ? PF_ALL : 0) | (bytes >= t.pf_min / 2 ? PF_FIRST : 0);
  if (L::whole_lines && bytes >= t.ln_min) f |= PF_LINES;
  if constexpr (L::wide) {
    if (bytes >= t.rows_min && bytes <= t.rows_max) f |= PF_ROWS;
    if (bytes >= t.ri_min)
      f |= (bytes <= t.ri4_max ? PF_RI4 : 0) | (bytes <= t.ri6_max ? PF_RI6 : 0) |
           (bytes <= t.ri8_max ? PF_RI8 : 0);
  }
  return f;
}

/* The plan of a transform with these factors and the twiddles wa (pass_twiddles).

   The drivers read all arguments of a pass from the plan. A driver that computes l1 and ido waits
   10 to 26 cycles per pass for a division. In short transforms this is a part of the time that
   counts.

   The pass of a split level gets one block of this level at a time, so its l1 is 1. The passes of
   the leaf blocks count l1 from the start of a leaf block. The twiddles are those of the whole
   transform. */
template <class L>
typename Fft<L>::Plan Fft<L>::pass_plan(const Factors& factors, const Scalar* wa, const Kind& kind)
{
  Plan plan;
  int  blocks = 1; /* the array that the pass gets is one of so many blocks */
  int  pf     = 0; /* the flags for an array of this size */
  plan.levels = has_split ? split_levels(factors, kind.vec_per_elem, kind.split_max) : 0;
  plan.count  = 0;
  factors.for_each_pass([&](int ip, int l1, int ido) {
    if (plan.count <= plan.levels) {
      blocks = l1;
      pf     = pf_flags((size_t) ip * ido * kind.vec_per_elem * sizeof(Vec), kind.thresholds);
    }
    plan.pass[plan.count++]  = {wa, ip, l1 / blocks, ido, pf};
    wa                      += (ip - 1) * ido * kind.vec_per_elem;
  });
  return plan;
}

/* one pass of the real forward transform */
template <class L>
void Fft<L>::rfftf_pass_ps(Pass pass, const Vec* in, Vec* out)
{
  PassRadices::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
    RealPass<L, P>::forward(pass.pf, pass.ido, pass.l1, in, out, pass.wa);
  });
}

/* One pass of the real backward transform. pf: the flags of the pass. They are an argument, because
   the first pass has others than the plan (first_pass_flags()). */
template <class L>
void Fft<L>::rfftb_pass_ps(Pass pass, const Vec* in, Vec* out, int pf)
{
  PassRadices::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
    RealPass<L, P>::backward(pf, pass.ido, pass.l1, in, out, pass.wa);
  });
}

/* one pass of the complex transforms: forward if isign is -1, backward if it is +1 */
template <class L>
void Fft<L>::cfft_pass_ps(Pass pass, const Vec* in, Vec* out, int isign)
{
  /* The vectors per row. If each call computes them, Clang and GCC make the drivers longer. The
     variable must not be const: GCC 7 stops with an internal error if it is. */
  int row = 2 * pass.ido;
  PassRadices::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
    CplxPass<L, P>::call(pass.pf, row, pass.l1, in, out, pass.wa, isign);
  });
}

/*
  The drivers run the passes first .. end-1 of a plan. These are all passes of a transform that is
  not split, or those of a leaf block of a split transform. There is at least one.

  In a composed real split, the sweep over the leaf blocks does their last pass in the plan, the one
  with ido == 1 (split_real_dein_composed, split_real_inter_composed). Then the range ends before
  that pass.
*/

/* the passes of the real forward transform, last to first */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf1_ps(const Pass* first, const Pass* end, const Vec* input,
                                        Vec* work1, Vec* work2)
{
  assert(first != end);
  PassArrays arrays(input, work1, work2);
  for (const Pass* pass = end; pass != first;) {
    --pass;
    rfftf_pass_ps(*pass, arrays.in, arrays.out);
    arrays.swap();
  }
  return arrays.result();
}

/* the passes of the real backward transform */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb1_ps(const Pass* first, const Pass* end, const Vec* input,
                                        Vec* work1, Vec* work2)
{
  assert(first != end);
  PassArrays  arrays(input, work1, work2);
  const Pass* pass = first;
  if constexpr (L::prefetch) {
    /* The first pass has a call of its own, because its flags differ. With one loop that picks the
       flags per pass, short real transforms ran 3 to 8% slower on a Core i7-8700B with Clang
       (lengths 64 to 160). Without L::prefetch both sets of flags choose the same kernel. */
    rfftb_pass_ps(*pass, arrays.in, arrays.out, first_pass_flags(pass->pf));
    arrays.swap();
    ++pass;
  }
  for (; pass != end; ++pass) {
    rfftb_pass_ps(*pass, arrays.in, arrays.out, pass->pf);
    arrays.swap();
  }
  return arrays.result();
}

/* passes of a complex transform, from arrays.in on */
template <class L>
void Fft<L>::cfft_passes(const Pass* first, const Pass* end, PassArrays& arrays, int isign)
{
  for (const Pass* pass = first; pass != end; ++pass) {
    cfft_pass_ps(*pass, arrays.in, arrays.out, isign);
    arrays.swap();
  }
}

/* the passes of a complex transform */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf1_ps(const Pass* first, const Pass* end, const Vec* input,
                                        Vec* work1, Vec* work2, int isign)
{
  assert(first != end);
  PassArrays arrays(input, work1, work2);
  cfft_passes(first, end, arrays, isign);
  return arrays.result();
}

/* The passes of the forward complex transform, from its interleaved input. The first pass
   uninterleaves the input while it reads it, as in split_top_ps, so this needs no sweep of its own.
   The passes write x and y in turn, x first. The input must not be x. It may be y: the second pass
   writes y after the first one has read all of the input. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf_il_ps(const Pass* first, const Pass* end, const Vec* input,
                                          Vec* x, Vec* y)
{
  assert(input != x && first->l1 == 1 && split_top_fused(first->ip, first->ido));
  /* This function needs only one mode, so it does not call split_top_ps, which can run all. */
  SplitTop<L>::template call_mode<SPLIT_TOP_IL>(first->ip, first->ido, input, x, first->wa, 0, 0, 0,
                                                first->pf);
  PassArrays arrays(x, x, y);
  cfft_passes(first + 1, end, arrays, -1);
  return arrays.result();
}

/* The passes of the backward complex transform. The last pass writes its output interleaved, so
   this needs no INTERLEAVE2 sweep over the result. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftb_il_ps(const Pass* first, const Pass* end, const Vec* input,
                                          Vec* work1, Vec* work2)
{
  PassArrays  arrays(input, work1, work2);
  const Pass* last = end - 1;
  cfft_passes(first, last, arrays, +1);
  /* factorize_complex puts 8, 6 or 4 last */
  RadixList<8, 6, 4>::dispatch(last->ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
    CplxPass<L, P>::backward_il(last->pf, last->l1, arrays.in, arrays.out);
  });
  return arrays.out;
}
