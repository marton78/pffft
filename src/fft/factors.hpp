/* The factors of the length of a transform, and the twiddles.

   Contract: The functions run when a setup is made. The length has no prime factor above 5
   (is_valid_size).

   Needs: the layout (pffft_layout.hpp), divide_out, max_fft_size and M_PI (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

/*
  The factors of a transform and the twiddles of its passes. n is the length
  in vectors: complex ones for a complex transform, real ones for a real
  transform. It is the length of the list of factors.

  The complex transforms and the backward real one run the passes in the
  order of the list, the forward real transform in the reverse order.
  l1 and ido of a pass are the same in all transforms (Factors::for_each_pass).
*/

namespace {

/* The factors of the length of a transform: 2, 3, 4, 5, 6 or 8 each. Each factor is the radix of a
   pass. */
struct Factors
{
  /* A transform has at most 16 factors: at most one of them is a 2 (RadixCounts), and 2 * 3^16 is
     more than max_fft_size. The list has more places than that: with 16, GCC unrolls the loops over
     the list. */
  static constexpr int max_count = 23;
  static_assert(max_fft_size < 2 * 43046721LL,
                "3^16 = 43046721: a transform can have more factors");

  int length, count = 0;
  int radix[max_count];

  /* a factor and how often it is in the list one after the other */
  struct Repeated
  {
    int radix, copies;
  };
  /* the factors of n in the order of `parts`. Their product is n. */
  template <int Parts> Factors(int n, const Repeated (&parts)[Parts]) : length(n)
  {
    [[maybe_unused]] int product = 1;
    for (const Repeated& part : parts) {
      assert(part.copies >= 0 && count + part.copies <= max_count);
      for (int i = 0; i < part.copies; ++i) {
        radix[count++]  = part.radix;
        product        *= part.radix;
      }
    }
    assert(product == n);
  }

  /* Calls visit(ip, l1, ido) for each pass, in the order of the factors:
       ip   the radix of the pass
       l1   the product of the factors before ip
       ido  the product of the factors after ip */
  template <class Visit> void for_each_pass(const Visit& visit) const
  {
    int l1 = 1;
    for (int k = 0; k < count; ++k) {
      const int ip = radix[k];
      visit(ip, l1, length / (l1 * ip));
      l1 *= ip;
    }
  }
};

/* How often 4, 2, 3 and 5 divide n, in this order: the 4s come first, so at most one 2 is left. */
struct RadixCounts
{
  int fours, twos, threes, fives;

  explicit RadixCounts(int n)
  : fours(divide_out(n, 4))
  , twos(divide_out(n, 2))
  , threes(divide_out(n, 3))
  , fives(divide_out(n, 5))
  {
    assert(n == 1);
  }
};

/* the cosine and the sine of an angle */
struct CosSin
{
  Scalar cos, sin;
};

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

  0 <= m, 0 < n, and 4*m must not overflow (n <= max_fft_size).
*/
CosSin cos_sin_2pi_ps(int m, int n)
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
void lane_twiddles(int N, int Ncvec, Scalar* e)
{
  constexpr int lanes = L::lanes;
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

/*
  The order of the factors, of a real transform and of a complex one.

  A radix-8 pass takes the place of a 2 and a 4, and a radix-6 pass that of a 2 and a 3. This saves
  one pass over the data. There is at most one such pass, and it is always the last one. There ido
  is 1, so the pass needs no twiddles. More radix-8 passes would have twiddles: complex transforms
  of length N = 16384 with four lanes ran 15 to 27% slower as 8, 8, 8, 8. The reason is probably
  that a butterfly of radix 8 with 7 products by twiddles needs about 40 vectors at a time.

  The order decides how the results are rounded. A change of the order changes their last bits.
*/

/* The factors of a real transform of n vectors, for example [4, 3, 5, 8]. If there is a 2 and a 4,
   the last pass has radix 8 or 6. It has radix 6 if there is a 3 and an array of the transform
   takes at most radix6_max bytes (pffft_tuning_t). In the cache the 6 was faster (transform length
   N = 384: f32 8 to 10% on two Xeons, 1% on an Apple M2; f64 3 to 9%), out of the cache slower
   (N = 24576: 1 to 5%).

   The 3s and 5s come after the 4s. Their ido is even if an 8 or a 6 follows, else odd. A 2 without
   a 4, which only one lane has, is the first factor. */
template <class L>
Factors factorize_real(int n, size_t radix6_max)
{
  const RadixCounts c(n);
  const bool        merge = c.twos && c.fours;
  const bool        six   = merge && c.threes && (size_t) n * sizeof(typename L::Vec) <= radix6_max;
  const bool        eight = merge && !six;
  const Factors::Repeated order[] = {
      {2, c.twos - six - eight},
      {4,      c.fours - eight},
      {3,       c.threes - six},
      {5,              c.fives},
      {6,                  six},
      {8,                eight}
  };
  return Factors(n, order);
}

/* The factors of a complex transform of n vectors, for example [5, 3, 4, 6]. The last pass has
   radix 6 if there is a 2 and a 3, and radix 8 if there is a 2 and a 4 but no 3. Only one lane has
   lengths with a 2 but neither a 3 nor a 4: the 2 is the first factor then. */
template <class L>
Factors factorize_complex(int n)
{
  RadixCounts c(n);
  /* Eight lanes: a 4 becomes two 2s if there is a 3 but no 2. One of them makes a radix-6 pass with
     a 3, the other stays, before the 6: n = 144 is [3, 4, 2, 6] and not [3, 3, 4, 4]. The number
     of passes is the same, but one fewer is a radix-3 pass with twiddles. With that pass, these
     lengths were up to 6% less accurate than with four lanes (f64, N = 1920). */
  const bool split4 = L::lanes == 8 && c.threes && c.fours && !c.twos;
  if (split4) {
    c.fours -= 1;
    c.twos   = 1; /* the one for the 6 */
  }
  const bool              six     = c.twos && c.threes;
  const bool              eight   = c.twos && c.fours && !six;
  const Factors::Repeated order[] = {
      {2, c.twos - six - eight},
      {5,              c.fives},
      {3,       c.threes - six},
      {4,      c.fours - eight},
      {2,               split4},
      {6,                  six},
      {8,                eight}
  };
  return Factors(n, order);
}

/* The twiddles of the passes: pass after pass in the order of the factors, and for each pass the
   legs j = 1 .. ip-1. The pairs of a leg are cos, sin of 2*pi*i*j*l1/n with i = 0 .. ido-1 in a
   complex transform, and i = 1 .. (ido-1)/2 in a real one. A leg takes ido elements of vec_per_elem
   scalars. So a real leg has one scalar at its end that is not used, or two if ido is even.

   wa has room for (n-1)*vec_per_elem scalars: the sum of (ip-1)*ido over the passes is n-1. */
void pass_twiddles(const Factors& factors, int vec_per_elem, Scalar* wa)
{
  const int  n    = factors.length;
  const bool real = vec_per_elem == 1;
  factors.for_each_pass([&](int ip, int l1, int ido) {
    const int first = real ? 1 : 0, pairs = real ? (ido - 1) / 2 : ido;
    for (int j = 1; j < ip; ++j) {
      for (int i = 0; i < pairs; ++i) {
        const CosSin w = cos_sin_2pi_ps((first + i) * j * l1, n);
        wa[2 * i]      = w.cos;
        wa[2 * i + 1]  = w.sin;
      }
      wa += ido * vec_per_elem;
    }
  });
}

} /* namespace */
