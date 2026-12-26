/* The factors of the length of a transform, and the twiddles.

   Contract: The functions run when a setup is made. The length has no prime factor above 5
   (is_valid_size).

   Needs: Fft, Factors (fft.hpp), M_PI (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

/*
  The factors of a transform and the twiddles of its passes. n is the length
  in vectors: complex ones for a complex transform, real ones for a real
  transform. It is the length of the list of factors.

  The complex transforms and the backward real one run the passes in the
  order of the list, the forward real transform in the reverse order. The pass
  of factor ip has
    l1   the product of the factors before ip,
    ido  n / (l1*ip), the product of the factors after ip,
  in all transforms.
*/

/* The factors of n, which are among the four of radices: each as often as possible, in the order of
   radices, but a 2 goes to the start of the list. */
static Factors decompose(int n, const int (&radices)[4])
{
  Factors factors;
  factors.ifac[0] = n;
  factors.ifac[1] = 0;
  for (int radix : radices) {
    for (; n % radix == 0; n /= radix) {
      if (radix == 2) factors.push_front(2);
      else factors.push_back(radix);
    }
  }
  assert(n == 1);
  return factors;
}

/*
  cos and sin of 2*pi*m/n, for every twiddle table of the setup.

  The function reduces the angle exactly, with integers, to one of at most
  pi/4. Then it evaluates the reduced angle in double precision. So the
  twiddles are within about an ulp of double precision, and as good as
  rounded in single precision.

  The shorter form cos(m*(2*pi/n)) rounds angles of up to 2*pi. The error
  grows with the angle, to several ulps near 2*pi. Every transform of a setup
  uses the same twiddles, so these errors do not average out: they add up over
  the passes. They were most of the error of the f64 transforms. The error of
  a complex transform of length 98304, against an exact one, was 7.0e-16. With
  these twiddles it is 2.7e-16.

  0 <= m, 0 < n, and 4*m must not overflow (n <= max_length).
*/
template <class L>
typename Fft<L>::CosSin Fft<L>::cos_sin_2pi_ps(int m, int n)
{
  m           %= n;
  const int q  = (4 * m) / n; /* the angle is (q + r/n)*pi/2, 0 <= r < n */
  const int r  = 4 * m - q * n;
  /* above pi/4: pi/2*r/n = pi/2 - pi/2*(n - r)/n */
  const bool   swap = 2 * r > n;
  const double x    = (0.5 * M_PI * (swap ? n - r : r)) / n; /* 0 <= x <= pi/4 */
  const double cx = cos(x), sx = sin(x);
  const Scalar c = (Scalar) (swap ? sx : cx), s = (Scalar) (swap ? cx : sx);
  switch (q) {
  case 0:
    return {c, s};
  case 1:
    return {-s, c};
  case 2:
    return {-c, -s};
  default:
    return {s, -c};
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
      const CosSin w                                 = cos_sin_2pi_ps((m + 1) * k, N);
      e[(2 * (i * (lanes - 1) + m) + 0) * lanes + j] = w.cos;
      e[(2 * (i * (lanes - 1) + m) + 1) * lanes + j] = -w.sin;
    }
  }
}

/* The factors of a real transform of n vectors, 8, 6, 5, 4, 3 or 2 each. An 8
   or a 6 is always the last factor, and there is at most one of them.
   radix6_max is the largest transform, in bytes per array of n vectors, that
   takes a radix-6 instead of a radix-8 pass where it can (pffft_tuning_t). */
template <class L>
Factors Fft<L>::factorize_real(int n, size_t radix6_max)
{
  Factors factors = decompose(n, {4, 2, 3, 5});

  /* decompose() puts the lone factor 2, if there is one, first, then the
     4s, then the 3s and 5s: [2, 4, ..., 3, ..., 5, ...]. Merge the 2 and a
     4 into a radix-8 pass at the end, where ido == 1 and the pass needs
     no twiddles, as factorize_complex does: [4, ..., 3, ..., 5, ..., 8]. The
     3s and 5s, which {4,2,3,5} puts last so that their ido is odd, then
     get an even ido, which their passes handle (see RealPass<L, 3>). The
     twiddle table is filled the same way for an even ido: (ido-1)/2 pairs
     per leg, i.e. none for the element ido-1, which needs none.

     Where there is a 3 and an array of the transform takes at most
     radix6_max (32 KiB by default), merge the 2 and a 3 into a radix-6 pass at the end
     instead: [4, ..., 3 (one fewer), ..., 5, ..., 6]. In cache that was
     faster than the radix-8 merge (transform length N = 384, i.e.
     n = 96: f32 8-10% on two Xeons, 1% on an Apple M2; f64 3-9%), out of
     cache slower (N = 24576, f32 and f64: 1-5%). */
  if (factors.count() >= 2 && factors.radix(0) == 2 && factors.radix(1) == 4) {
    int k3 = 2; /* the first 3, if there is one */
    while (k3 < factors.count() && factors.radix(k3) != 3) ++k3;
    const bool radix6 = k3 < factors.count() && (size_t) n * sizeof(Vec) <= radix6_max;
    factors.erase(radix6 ? k3 : 1);
    factors.erase(0);
    factors.push_back(radix6 ? 6 : 8);
  }
  return factors;
}

/* the position of the last factor 3, or -1 */
static int last_radix3(const Factors& factors)
{
  int k = factors.count() - 1;
  while (k >= 0 && factors.radix(k) != 3) --k;
  return k;
}

/* The factors of a complex transform of n vectors, 8, 6, 5, 4, 3 or 2 each. An
   8 or a 6 is always the last factor, and there is at most one of them. */
template <class L>
Factors Fft<L>::factorize_complex(int n)
{
  Factors factors = decompose(n, {5, 3, 4, 2});

  /* decompose() puts the lone factor 2, if there is one, first and the 4s
     last: [2, ..., 4]. Merge the 2 into the last 4 as one radix-8 pass:
     one pass fewer over the data, and the radix-2 pass that goes away is
     one with twiddles. The last pass has ido == 1 (one complex
     element per row), hence no twiddles, so passf8 holds only its 8 inputs
     and temporaries. Factoring by {5,3,8,4,2} instead, which makes all
     but the last radix-8 pass one with twiddles, made complex transforms of
     length N = 16384 with four lanes (n = N/4 = 4096: 8, 8, 8, 8) 15-27%
     slower, likely because a radix-8 butterfly with 7 twiddle multiplies
     holds about 40 vectors live.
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
    if (factors.count() >= 2 && factors.radix(0) != 2 && factors.radix(factors.count() - 1) == 4 &&
        last_radix3(factors) >= 0)
    {
      factors.erase(factors.count() - 1);
      factors.push_back(2);
      factors.push_front(2);
    }
  }
  if (factors.count() >= 2 && factors.radix(0) == 2) {
    const int k3 = last_radix3(factors), last = factors.count() - 1;
    if (k3 >= 0 || factors.radix(last) == 4) {
      factors.erase(k3 >= 0 ? k3 : last);
      factors.erase(0);
      factors.push_back(k3 >= 0 ? 6 : 8);
    }
  }
  return factors;
}

/* The twiddles of the passes of a real transform of n vectors with these
   factors, as rfftf1_ps, rfftb1_ps and pass_plan take them: pass after
   pass in the order of the factors, and for each pass the legs j = 1..ip-1, of
   ido scalars each. A leg holds the pairs
     cos, sin of 2*pi*i*j*l1/n    for i = 1 .. (ido-1)/2.
   One scalar of a leg remains unused if ido is odd, two if ido is even. The
   last pass has ido == 1 and so no twiddles. wa has room for n-1 scalars, the
   sum of (ip-1)*ido over the passes. */
template <class L>
void Fft<L>::pass_twiddles_real(const Factors& factors, Scalar* wa)
{
  const int n  = factors.length();
  int       l1 = 1;
  for (int k = 0; k < factors.count(); ++k) {
    const int ip = factors.radix(k), ido = n / (l1 * ip);
    for (int j = 1; j < ip; ++j) {
      for (int i = 1; 2 * i < ido; ++i) {
        const CosSin w = cos_sin_2pi_ps(i * j * l1, n);
        wa[2 * i - 2]  = w.cos;
        wa[2 * i - 1]  = w.sin;
      }
      wa += ido;
    }
    l1 *= ip;
  }
}

/* The twiddles of the passes of a complex transform of n vectors with these
   factors, as cfftf1_ps and pass_plan take them: pass after pass in the
   order of the factors, and for each pass the legs j = 1..ip-1, of ido pairs
   each. A leg holds the pairs
     cos, sin of 2*pi*i*j*l1/n    for i = 0 .. ido-1.
   wa has room for 2*(n-1) scalars, twice the sum of (ip-1)*ido over the
   passes. */
template <class L>
void Fft<L>::pass_twiddles_complex(const Factors& factors, Scalar* wa)
{
  const int n  = factors.length();
  int       l1 = 1;
  for (int k = 0; k < factors.count(); ++k) {
    const int ip = factors.radix(k), ido = n / (l1 * ip);
    for (int j = 1; j < ip; ++j) {
      for (int i = 0; i < ido; ++i) {
        const CosSin w = cos_sin_2pi_ps(i * j * l1, n);
        wa[2 * i]      = w.cos;
        wa[2 * i + 1]  = w.sin;
      }
      wa += 2 * ido;
    }
    l1 *= ip;
  }
}
