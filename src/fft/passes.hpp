/* The passes of a transform one after the other: rfftf1_ps, rfftb1_ps and cfftf1_ps.
   rfftf_pass_ps, rfftb_pass_ps and cfft_pass_ps run one pass.

   Contract: The input may be one of the work arrays. The passes write work1 and work2 in turn,
   and the functions return the one with the result (PassArrays).

   Needs: Fft, the templates of the passes, PassRadices (radix.hpp), the flags (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

/* one pass of the real forward transform; pf: its flags */
template <class L>
void Fft<L>::rfftf_pass_ps(Pass pass, const Vec* in, Vec* out, int pf)
{
  PassRadices::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
    RealPass<L, P>::forward(pf, pass.ido, pass.l1, in, out, pass.wa);
  });
}

/* one pass of the real backward transform */
template <class L>
void Fft<L>::rfftb_pass_ps(Pass pass, const Vec* in, Vec* out, int pf)
{
  PassRadices::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
    RealPass<L, P>::backward(pf, pass.ido, pass.l1, in, out, pass.wa);
  });
}

/* one pass of the complex transforms: forward if isign is -1, backward if it is +1 */
template <class L>
void Fft<L>::cfft_pass_ps(Pass pass, const Vec* in, Vec* out, int isign, int pf)
{
  /* The vectors per row. If each call computes them, Clang and GCC make the drivers longer. The
     variable must not be const: GCC 7 stops with an internal error if it is. */
  int row = 2 * pass.ido;
  PassRadices::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
    CplxPass<L, P>::call(pf, row, pass.l1, in, out, pass.wa, isign);
  });
}

/*
  The passes of a transform of length n with the factors ifac and the twiddles wa (pass_twiddles).
  pf are the flags for arrays of this length (pf_flags()).

  These functions compute l1 and ido for each pass. Two kinds of transforms use them: those of one
  lane, and the blocks of the split transforms. The other transforms read l1 and ido from the plan
  of the setup (plan.hpp).

  The real transforms run the passes of the first nf factors. nf is the number of factors, or one
  less. In the second case, the sweep of a composed split does the pass that is missing, the one
  with ido == 1 (split_real_dein_composed, split_real_inter_composed).

  rfftb1_ps picks the flags of each pass in its loop. rfftb1_plan_ps has a call of its own for the
  first pass, because the choice costs time in short transforms. The blocks here are long, and one
  lane has no prefetches.
*/

template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf1_ps(int n, int nf, const Vec* input, Vec* work1, Vec* work2,
                                        const Scalar* wa, const int* ifac, int pf)
{
  assert(nf == ifac[1] || nf == ifac[1] - 1);
  PassArrays arrays(input, work1, work2);
  int        ido = nf == ifac[1] ? 1 : ifac[2 + nf];
  for (int k = nf - 1; k >= 0; --k) {
    const int ip = ifac[2 + k], m = ip * ido;
    /* the twiddles of the passes with a larger ido take n - m scalars */
    rfftf_pass_ps({wa + (n - m), ip, n / m, ido}, arrays.in, arrays.out, pf);
    arrays.swap();
    ido = m;
  }
  return arrays.result();
}

template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb1_ps(int n, int nf, const Vec* input, Vec* work1, Vec* work2,
                                        const Scalar* wa, const int* ifac, int pf)
{
  assert(nf == ifac[1] || nf == ifac[1] - 1);
  PassArrays arrays(input, work1, work2);
  int        l1 = 1;
  for (int k = 0; k < nf; ++k) {
    const int ip = ifac[2 + k], ido = n / (ip * l1);
    rfftb_pass_ps({wa, ip, l1, ido}, arrays.in, arrays.out, k == 0 ? first_pass_flags(pf) : pf);
    arrays.swap();
    wa += (ip - 1) * ido;
    l1 *= ip;
  }
  return arrays.result();
}

template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf1_ps(int n, const Vec* input, Vec* work1, Vec* work2,
                                        const Scalar* wa, const int* ifac, int isign, int pf)
{
  PassArrays arrays(input, work1, work2);
  int        l1 = 1;
  for (int k = 0; k < ifac[1]; ++k) {
    const int ip = ifac[2 + k], ido = n / (ip * l1);
    cfft_pass_ps({wa, ip, l1, ido}, arrays.in, arrays.out, isign, pf);
    arrays.swap();
    wa += (ip - 1) * 2 * ido;
    l1 *= ip;
  }
  return arrays.result();
}
