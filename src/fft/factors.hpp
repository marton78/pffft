/* The factors of the length of a transform, and the twiddles.

   Contract: The functions run when a setup is made. factorize_real and factorize_complex
   return false if the length has a prime factor above 5.

   Needs: Fft, IFAC_MAX_SIZE (fft.hpp), M_PI (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

/*
  The factors of a transform and the twiddles of its passes. n is the length
  in vectors: complex ones for a complex transform, real ones for a real
  transform.

  A list of factors, ifac, has IFAC_MAX_SIZE elements: ifac[0] is n, ifac[1]
  the number of factors, and the factors start at ifac[2]. Each factor is the
  radix of a pass. The complex transforms and the backward real one run the
  passes in the order of the list, the forward real transform in the reverse
  order. The pass of factor ip has
    l1   the product of the factors before ip,
    ido  n / (l1*ip), the product of the factors after ip,
  in all transforms.
*/

/* Divides n by the numbers in ntryh (0 ends them), by each one as often as
   possible, and writes the list ifac. The factors are in the order of ntryh,
   but a 2 goes to the start of the list. Returns false if n has other factors
   too: the list then holds only those found. */
static bool decompose(int n, int* ifac, const int* ntryh)
{
  int nl = n, nf = 0, i, j = 0;
  for (j = 0; ntryh[j]; ++j) {
    int ntry = ntryh[j];
    while (nl != 1) {
      int nq = nl / ntry;
      int nr = nl - ntry * nq;
      if (nr == 0) {
        assert(2 + nf < IFAC_MAX_SIZE);
        ifac[2 + nf++] = ntry;
        nl             = nq;
        if (ntry == 2 && nf != 1) {
          for (i = 2; i <= nf; ++i) {
            int ib       = nf - i + 2;
            ifac[ib + 1] = ifac[ib];
          }
          ifac[2] = 2;
        }
      } else break;
    }
  }
  ifac[0] = n;
  ifac[1] = nf;
  return nl == 1;
}

/*
  cos and sin of 2*pi*m/n, for every twiddle table of the setup.

  m is reduced exactly, in integers, to the first quadrant and then to an
  angle of at most pi/4, and only that angle is rounded, once, in double
  precision: the twiddles are within about an ulp of double precision (and
  as good as rounded in single). Computing cos(fi*(ld*(2*pi/n))) instead
  rounds the angle three times and leaves an error proportional to it, up
  to several ulps near 2*pi; that error is the same in every transform of
  the setup, so it adds up over the passes rather than averaging out, and
  it was most of the error of the f64 transforms (complex 98304: 7.0e-16
  against an exact transform, 2.7e-16 with these twiddles).
  0 <= m, 0 < n, and 4*m must not overflow (n <= max_length).
*/
template <class L>
void Fft<L>::cos_sin_2pi_ps(int m, int n, Scalar* c, Scalar* s)
{
  int    q, r, swap = 0;
  double x, cx, sx, t;
  m %= n;
  q  = (4 * m) / n; /* the angle is (q + r/n)*pi/2, 0 <= r < n */
  r  = 4 * m - q * n;
  if (2 * r > n) { /* pi/2*r/n = pi/2 - pi/2*(n - r)/n */
    r    = n - r;
    swap = 1;
  }
  x  = (0.5 * M_PI * r) / n; /* 0 <= x <= pi/4 */
  cx = cos(x);
  sx = sin(x);
  if (swap) {
    t  = cx;
    cx = sx;
    sx = t;
  }
  switch (q) {
  case 0:
    *c = (Scalar) cx;
    *s = (Scalar) sx;
    break;
  case 1:
    *c = (Scalar) -sx;
    *s = (Scalar) cx;
    break;
  case 2:
    *c = (Scalar) -cx;
    *s = (Scalar) -sx;
    break;
  default:
    *c = (Scalar) sx;
    *s = (Scalar) -cx;
    break;
  }
}

/* The twiddles that combine the lanes of a transform of length N, for the
   reordering (finalize and preprocess): for k = 0 .. Ncvec-1 and
   m = 1 .. lanes-1 the pair
     cos, sin of -2*pi*m*k/N.
   e holds a block of 2*(lanes-1) vectors for every `lanes` values of k: the
   cosines of m = 1, one k per lane, then the sines of m = 1, the cosines of
   m = 2 and so on. Ncvec is a multiple of lanes. One lane needs none. */
template <class L>
void Fft<L>::lane_twiddles(int N, int Ncvec, Scalar* e)
{
  for (int k = 0; k < Ncvec; ++k) {
    int i = k / lanes;
    int j = k % lanes;
    for (int m = 0; m < lanes - 1; ++m) {
      Scalar *c  = &e[(2 * (i * (lanes - 1) + m) + 0) * lanes + j],
             *sn = &e[(2 * (i * (lanes - 1) + m) + 1) * lanes + j];
      cos_sin_2pi_ps((m + 1) * k, N, c, sn);
      *sn = -*sn;
    }
  }
}

/* The factors of a real transform of n vectors, 8, 6, 5, 4, 3 or 2 each. An 8
   or a 6 is always the last factor, and there is at most one of them.
   radix6_max is the largest transform, in bytes per array of n vectors, that
   takes a radix-6 instead of a radix-8 pass where it can (pffft_tuning_t).
   Returns false if n has a prime factor other than 2, 3 and 5. */
template <class L>
bool Fft<L>::factorize_real(int n, int* ifac, size_t radix6_max)
{
  static const int ntryh[] = {4, 2, 3, 5, 0};
  int              k1;

  if (!decompose(n, ifac, ntryh)) return false;
  int nf = ifac[1];

  /* decompose() puts the lone factor 2, if there is one, first, then the
     4s, then the 3s and 5s: [2, 4, ..., 3, ..., 5, ...]. Merge the 2 and a
     4 into a radix-8 pass at the end, where ido == 1 and Real8 needs
     no twiddles, as factorize_complex does: [4, ..., 3, ..., 5, ..., 8]. The
     3s and 5s, which {4,2,3,5} puts last so that their ido is odd, then
     get an even ido, which their passes handle (see Real3). The
     twiddle table is filled the same way for an even ido: (ido-1)/2 pairs
     per leg, i.e. none for the element ido-1, which needs none.

     Where there is a 3 and an array of the transform takes at most
     radix6_max (32 KiB by default), merge the 2 and a 3 into a radix-6 pass at the end
     instead: [4, ..., 3 (one fewer), ..., 5, ..., 6]. In cache that was
     faster than the radix-8 merge (transform length N = 384, i.e.
     n = 96: f32 8-10% on two Xeons, 1% on an Apple M2; f64 3-9%), out of
     cache slower (N = 24576, f32 and f64: 1-5%). */
  if (nf >= 2 && ifac[2] == 2 && ifac[3] == 4) {
    int i3 = 0;
    if ((size_t) n * sizeof(Vec) <= radix6_max)
      for (k1 = 4; k1 <= nf + 1; ++k1)
        if (ifac[k1] == 3) {
          i3 = k1;
          break;
        }
    if (i3) {
      for (k1 = 2; k1 < i3 - 1; ++k1) ifac[k1] = ifac[k1 + 1];
      for (k1 = i3 - 1; k1 < nf; ++k1) ifac[k1] = ifac[k1 + 2];
      ifac[nf] = 6;
    } else {
      for (k1 = 2; k1 < nf; ++k1) ifac[k1] = ifac[k1 + 2];
      ifac[nf] = 8;
    }
    ifac[1] = --nf;
  }
  return true;
}

/* The factors of a complex transform of n vectors, 8, 6, 5, 4, 3 or 2 each. An
   8 or a 6 is always the last factor, and there is at most one of them.
   Returns false if n has a prime factor other than 2, 3 and 5. */
template <class L>
bool Fft<L>::factorize_complex(int n, int* ifac)
{
  static const int ntryh[] = {5, 3, 4, 2, 0};
  int              k1;

  if (!decompose(n, ifac, ntryh)) return false;
  int nf = ifac[1];

  /* decompose() puts the lone factor 2, if there is one, first and the 4s
     last: [2, ..., 4]. Merge the 2 into the last 4 as one radix-8 pass:
     one pass fewer over the data, and the radix-2 pass that goes away is
     one with twiddles. The last pass has ido == 1 (idot == 2 in
     cfftf1_ps), hence no twiddles, so passf8 holds only its 8 inputs
     and temporaries. Factoring by {5,3,8,4,2} instead, which makes all
     but the last radix-8 pass one with twiddles, made complex transforms of
     length N = 16384 with four lanes (n = N/4 = 4096: 8, 8, 8, 8) 15-27%
     slower (2ce8a89), likely because a radix-8 butterfly with 7 twiddle
     multiplies holds about 40 vectors live.
     Where there is also a 3, the 2 and a 3 become a radix-6 pass at the
     end instead, as twiddle-free as the radix-8 one (passf6):
     [2, 5.., 3, 3.., 4..] -> [5.., 3.., 4.., 6]. The radix-2 and a
     radix-3 pass with twiddles go away, and all the 4s stay. The other
     factors keep their order.
     With one lane, n may have no factor 4. Then:
     - a 2 and a 3 still become a 6 at the end: n = 6 is [6], n = 18 is
       [3, 6], n = 30 is [5, 6];
     - a 2 without a 3 stays a radix-2 pass, the first: n = 2 is [2],
       n = 10 is [2, 5];
     - without a 2, the factors stay as they are, and the last pass is a 3
       or a 5: n = 15 is [5, 3].
     pass_twiddles_complex writes only trivial twiddles for the 6 (ido == 1),
     and passf6 does not read them, as for the 8. */
  if constexpr (lanes == 8) {
    /* Eight lanes, where n = N/8 has a 3 but no lone 2 (an even power of 2):
       the last 4 becomes 2*2. One 2 is merged with a 3 below, the other
       stays a radix-2 pass:
       [5.., 3, 3.., 4.., 4] -> [2, 5.., 3, 3.., 4.., 2] ->
       [5.., 3.., 4.., 2, 6]. The number of passes stays the same, and so do
       the other 3s: n = 144 is [3, 3, 4, 4] at first and [3, 4, 2, 6] at the
       end. The radix-3 pass with twiddles that goes away made those lengths
       up to 6% less accurate than four lanes (f64 complex 1920). Four lanes
       keep their factors, and their bits. */
    if (nf >= 2 && ifac[2] != 2 && ifac[nf + 1] == 4) {
      int k3 = 0;
      for (k1 = 2; k1 <= nf + 1; ++k1)
        if (ifac[k1] == 3) k3 = k1;
      if (k3) {
        assert(nf + 3 <= IFAC_MAX_SIZE);
        for (k1 = nf + 1; k1 >= 2; --k1) ifac[k1 + 1] = ifac[k1];
        ifac[2]      = 2;
        ifac[nf + 2] = 2;
        ifac[1]      = ++nf;
      }
    }
  }
  if (nf >= 2 && ifac[2] == 2) {
    int k3 = 0;
    for (k1 = 3; k1 <= nf + 1; ++k1)
      if (ifac[k1] == 3) k3 = k1;
    if (k3) {
      int m = 2;
      for (k1 = 3; k1 <= nf + 1; ++k1)
        if (k1 != k3) ifac[m++] = ifac[k1];
      ifac[m] = 6; /* m == nf */
      ifac[1] = --nf;
    } else if (ifac[nf + 1] == 4) {
      for (k1 = 2; k1 <= nf; ++k1) ifac[k1] = ifac[k1 + 1];
      ifac[nf] = 8;
      ifac[1]  = --nf;
    }
  }
  return true;
}

/* The twiddles of the passes of a real transform of n vectors with the
   factors ifac, as rfftf1_ps, rfftb1_ps and pass_plan take them: pass after
   pass in the order of the factors, and for each pass the legs j = 1..ip-1, of
   ido scalars each. A leg holds the pairs
     cos, sin of 2*pi*i*j*l1/n    for i = 1 .. (ido-1)/2.
   One scalar of a leg remains unused if ido is odd, two if ido is even. The
   last pass has ido == 1 and so no twiddles. wa has room for n-1 scalars, the
   sum of (ip-1)*ido over the passes. */
template <class L>
void Fft<L>::pass_twiddles_real(int n, const int* ifac, Scalar* wa)
{
  int l1 = 1;
  for (int k = 0; k < ifac[1]; ++k) {
    int ip = ifac[2 + k], ido = n / (l1 * ip);
    for (int j = 1; j < ip; ++j) {
      for (int i = 1; 2 * i < ido; ++i)
        cos_sin_2pi_ps(i * j * l1, n, &wa[2 * i - 2], &wa[2 * i - 1]);
      wa += ido;
    }
    l1 *= ip;
  }
}

/* The twiddles of the passes of a complex transform of n vectors with the
   factors ifac, as cfftf1_ps and pass_plan take them: pass after pass in the
   order of the factors, and for each pass the legs j = 1..ip-1, of ido pairs
   each. A leg holds the pairs
     cos, sin of 2*pi*i*j*l1/n    for i = 0 .. ido-1.
   wa has room for 2*(n-1) scalars, twice the sum of (ip-1)*ido over the
   passes. */
template <class L>
void Fft<L>::pass_twiddles_complex(int n, const int* ifac, Scalar* wa)
{
  int l1 = 1;
  for (int k = 0; k < ifac[1]; ++k) {
    int ip = ifac[2 + k], ido = n / (l1 * ip);
    for (int j = 1; j < ip; ++j) {
      for (int i = 0; i < ido; ++i) cos_sin_2pi_ps(i * j * l1, n, &wa[2 * i], &wa[2 * i + 1]);
      wa += 2 * ido;
    }
    l1 *= ip;
  }
}
