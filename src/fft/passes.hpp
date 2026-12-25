/* The passes of a transform one after the other: rfftf1_ps, rfftb1_ps and cfftf1_ps.
   rfftf_pass_ps, rfftb_pass_ps and cfft_pass_ps find the kernel for the radix of a pass.

   Contract: The input may be one of the work arrays. The passes write work1 and work2 in turn,
   and the functions return the one with the result.

   Needs: Fft, the templates of the passes, the flags (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

/* one radix-ip pass of the real forward FFT, as in rfftf1_ps; wa: its twiddles */
template <class L>
void Fft<L>::rfftf_pass_ps(int ip, int ido, int l1, const Vec* in, Vec* out, const Scalar* wa,
                           [[maybe_unused]] int pf)
{
  switch (ip) {
  case 5: {
    int ix2 = ido;
    int ix3 = ix2 + ido;
    int ix4 = ix3 + ido;
    Real5<L>::callf(pf, ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], &wa[ix4]);
  } break;
  case 8:
    assert(ido == 1);
    Real8<L>::radf8(l1, in, out);
    break;
  case 6:
    assert(ido == 1);
    Real6<L>::radf6(l1, in, out);
    break;
  case 4: {
    int ix2 = ido;
    int ix3 = ix2 + ido;
    Real4<L>::callf(pf, ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3]);
  } break;
  case 3: {
    int ix2 = ido;
    Real3<L>::callf(pf, ido, l1, in, out, &wa[0], &wa[ix2]);
  } break;
  case 2:
    Real2<L>::callf(pf, ido, l1, in, out, &wa[0]);
    break;
  default:
    assert(0);
    break;
  }
}

/* one radix-ip pass of the real backward FFT, as in rfftb1_ps */
template <class L>
void Fft<L>::rfftb_pass_ps(int ip, int ido, int l1, const Vec* in, Vec* out, const Scalar* wa,
                           [[maybe_unused]] int pf)
{
  switch (ip) {
  case 5: {
    int ix2 = ido;
    int ix3 = ix2 + ido;
    int ix4 = ix3 + ido;
    Real5<L>::callb(pf, ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], &wa[ix4]);
  } break;
  case 8:
    assert(ido == 1);
    Real8<L>::callb(pf, l1, in, out);
    break;
  case 6:
    assert(ido == 1);
    Real6<L>::callb(pf, l1, in, out);
    break;
  case 4: {
    int ix2 = ido;
    int ix3 = ix2 + ido;
    Real4<L>::callb(pf, ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3]);
  } break;
  case 3: {
    int ix2 = ido;
    Real3<L>::callb(pf, ido, l1, in, out, &wa[0], &wa[ix2]);
  } break;
  case 2:
    Real2<L>::callb(pf, ido, l1, in, out, &wa[0]);
    break;
  default:
    assert(0);
    break;
  }
}

/* pf_mask: pf_flags() of its arrays, of which only pass_flags counts here */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf1_ps(int n, const Vec* input_readonly, Vec* work1, Vec* work2,
                                        const Scalar* wa, const int* ifac, int pf_mask)
{
  Vec*                       in  = (Vec*) input_readonly;
  Vec*                       out = (in == work2 ? work1 : work2);
  int                        nf  = ifac[1];
  int                        l2  = n;
  int                        iw  = n - 1;
  [[maybe_unused]] const int pf  = pf_mask & pass_flags; /* the same for every pass */
  assert(in != out && work1 != work2);
  for (int k1 = 1; k1 <= nf; ++k1) {
    int kh   = nf - k1;
    int ip   = ifac[kh + 2];
    int l1   = l2 / ip;
    int ido  = n / l2;
    iw      -= (ip - 1) * ido;
    rfftf_pass_ps(ip, ido, l1, in, out, &wa[iw], pf);
    l2 = l1;
    if (out == work2) {
      out = work1;
      in  = work2;
    } else {
      out = work2;
      in  = work1;
    }
  }
  return in; /* the last pass wrote it as `out` */
}

/* the passes first .. last of rfftb1_ps, all with the prefetching pf; l1, iw
   and the buffers carry from one call to the next */
template <class L>
void Fft<L>::rfftb1_passes(int first, int last, int n, const Scalar* wa, const int* ifac, int pf,
                           int& l1, int& iw, Vec*& in, Vec*& out, Vec* work1, Vec* work2)
{
  for (int k1 = first; k1 <= last; k1++) {
    int ip  = ifac[k1 + 1];
    int l2  = ip * l1;
    int ido = n / l2;
    rfftb_pass_ps(ip, ido, l1, in, out, &wa[iw], pf);
    l1  = l2;
    iw += (ip - 1) * ido;
    if (out == work2) {
      out = work1;
      in  = work2;
    } else {
      out = work2;
      in  = work1;
    }
  }
}

/* pf_mask: pf_flags() of its arrays */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb1_ps(int n, const Vec* input_readonly, Vec* work1, Vec* work2,
                                        const Scalar* wa, const int* ifac, int pf_mask)
{
  Vec*                       in  = (Vec*) input_readonly;
  Vec*                       out = (in == work2 ? work1 : work2);
  int                        nf  = ifac[1];
  int                        l1  = 1;
  int                        iw  = 0;
  [[maybe_unused]] const int pf  = pf_mask & pass_flags; /* the same for every pass */
  /* the first pass writes a buffer this transform has not touched yet,
     often out of L1: its stores stall without prefetches already from half
     of the prefetch threshold on (f64 real 1920 to 2560 on Xeons: 2 to 9%) */
  [[maybe_unused]] const int pf_first = (pf_mask & PF_FIRST ? PF_ALL : 0) | (pf_mask & PF_LINES);
  assert(in != out);
  if constexpr (L::prefetch) {
    /* The first pass has a call of its own, because its flags differ. With one loop that picks the
       flags per pass, short real transforms ran 3 to 8% slower on a Core i7-8700B with Clang
       (lengths 64 to 160). Without L::prefetch the flags do not differ. */
    rfftb1_passes(1, 1, n, wa, ifac, pf_first, l1, iw, in, out, work1, work2);
    rfftb1_passes(2, nf, n, wa, ifac, pf, l1, iw, in, out, work1, work2);
  } else {
    rfftb1_passes(1, nf, n, wa, ifac, pf, l1, iw, in, out, work1, work2);
  }
  return in; /* the last pass wrote it as `out` */
}

/* one radix-ip pass of the complex FFT, as in cfftf1_ps; wa: its twiddles */
template <class L>
void Fft<L>::cfft_pass_ps(int ip, int ido, int l1, const Vec* in, Vec* out, const Scalar* wa,
                          int isign, [[maybe_unused]] int pf)
{
  int idot = ido + ido;
  switch (ip) {
  case 8: {
    Cplx8<L>::call(pf, idot, l1, in, out, isign);
  } break;
  case 6: {
    Cplx6<L>::call(pf, idot, l1, in, out, isign);
  } break;
  case 5: {
    int ix2 = idot;
    int ix3 = ix2 + idot;
    int ix4 = ix3 + idot;
    Cplx5<L>::passf5(idot, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], &wa[ix4], isign);
  } break;
  case 4: {
    int ix2 = idot;
    int ix3 = ix2 + idot;
    Cplx4<L>::call(pf, idot, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], isign);
  } break;
  case 2: {
    Cplx2<L>::passf2(idot, l1, in, out, &wa[0], isign);
  } break;
  case 3: {
    int ix2 = idot;
    Cplx3<L>::call(pf, idot, l1, in, out, &wa[0], &wa[ix2], isign);
  } break;
  default:
    assert(0);
  }
}

/* pf_mask: pf_flags() of its arrays, of which only pass_flags counts here.
   Not inlined: the split transforms call it for their blocks, out of line
   as when the transforms that are not split called it too. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfftf1_ps(int n, const Vec* input_readonly, Vec* work1, Vec* work2,
                                        const Scalar* wa, const int* ifac, int isign, int pf_mask)
{
  Vec*                       in  = (Vec*) input_readonly;
  Vec*                       out = (in == work2 ? work1 : work2);
  int                        nf  = ifac[1];
  int                        l1  = 1;
  int                        iw  = 0;
  [[maybe_unused]] const int pf  = pf_mask & pass_flags; /* the same for every pass */
  assert(in != out && work1 != work2);
  for (int k1 = 2; k1 <= nf + 1; k1++) {
    int ip  = ifac[k1];
    int l2  = ip * l1;
    int ido = n / l2;
    cfft_pass_ps(ip, ido, l1, in, out, &wa[iw], isign, pf);
    l1  = l2;
    iw += (ip - 1) * 2 * ido;
    if (out == work2) {
      out = work1;
      in  = work2;
    } else {
      out = work2;
      in  = work1;
    }
  }

  return in; /* the last pass wrote it as `out` */
}
