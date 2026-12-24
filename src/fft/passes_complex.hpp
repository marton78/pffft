/* one radix-ip pass of the complex FFT, as in cfftf1_ps; wa: its twiddles */
template <class L>
void Fft<L>::cfft_pass_ps(int ip, int ido, int l1, const Vec* in, Vec* out, const Scalar* wa,
                          int isign, int pf)
{
  int idot = ido + ido;
  (void) pf;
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
  Vec*      in  = (Vec*) input_readonly;
  Vec*      out = (in == work2 ? work1 : work2);
  int       nf  = ifac[1], k1;
  int       l1  = 1;
  int       iw  = 0;
  const int pf  = pf_mask & pass_flags; /* the same for every pass */
  (void) pf;
  assert(in != out && work1 != work2);
  for (k1 = 2; k1 <= nf + 1; k1++) {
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

  return in; /* this is in fact the output .. */
}
