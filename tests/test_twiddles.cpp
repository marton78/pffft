// All twiddles of many lengths against exact values.
//
// The test compiles the library's source, because the twiddles are private. It has two parts:
// - the functions that make the twiddles (src/fft/twiddles.hpp), for one, four and eight lanes,
//   whatever the lanes of this build are;
// - setups with the lanes of this build, for several tunings: the plan must point to the twiddles
//   of each pass.
//
// The exact values are in double-double arithmetic, about 1e-30 from the true ones. The test
// computes them over the whole circle, not by the symmetry that the library uses.

#ifdef PFFFT_ENABLE_DOUBLE
#  include "pffft_f64.cpp"
#else
#  include "pffft_f32.cpp"
#endif

#include "double_double.h"
#include <cfloat>
#include <cstdio>

// The largest error that a twiddle may have, in ulps of the exact value. Rounding alone gives 0.5.
// A single precision twiddle is a rounded double, so it has hardly more. A double precision one
// also has the error of its angle, up to 2.4 ulps, and that of sin() or cos(). The largest error
// that was measured is 2.41 ulps. An angle that is not reduced to one of at most pi/4 has more.
static constexpr double max_ulps = sizeof(Scalar) == sizeof(float) ? 0.50001 : 3.0;
static constexpr int    digits   = sizeof(Scalar) == sizeof(float) ? FLT_MANT_DIG : DBL_MANT_DIG;

static int    errors = 0;
static double worst  = 0;  // the largest error so far, in ulps

// what the functions for the twiddles use of a layout. HasReal: the layout has real transforms.
// With eight lanes, Roots has a second table then.
template <int Lanes, bool HasReal> struct TestLayout
{
  static constexpr int  lanes            = Lanes;
  static constexpr int  block_twiddles   = 2 * (Lanes - 1);
  static constexpr bool has_real         = HasReal;
  static constexpr bool has_split_radix8 = true;

  struct Vec
  {
    Scalar lane[Lanes];
  };
};

// w(m) = exp(2*pi*i*m/N) for all m, from products of a coarse angle and a fine one
class ExactRoots
{
public:
  static constexpr int fine_count = 512;

  explicit ExactRoots(int n) : N(n), coarse(static_cast<cdd*>(malloc((n / fine_count + 1) * sizeof(cdd))))
  {
    if (!coarse) abort();
    for (int i = 0; i <= n / fine_count; ++i) coarse[i] = root(i * fine_count);
    for (int i = 0; i < fine_count && i < n; ++i) fine[i] = root(i);
  }
  ~ExactRoots() { free(coarse); }
  ExactRoots(const ExactRoots&)            = delete;
  ExactRoots& operator=(const ExactRoots&) = delete;

  cdd at(int m) const { return cdd_mul(coarse[m / fine_count], fine[m % fine_count]); }

  const int N;

private:
  cdd root(int m) const
  {
    cdd w;
    dd_sincos(dd_angle(size_t(m), size_t(N)), &w.re, &w.im);
    return w;
  }

  cdd* coarse;
  cdd  fine[fine_count];
};

// the error of x in ulps of the exact value. The library must give exactly 0, 1 and -1.
static double ulps(Scalar x, dd exact)
{
  const double error = fabs((x - exact.hi) - exact.lo);
  if (fabs(exact.hi) < 1e-20 || fabs(fabs(exact.hi) - 1) < 1e-20)
    return x == Scalar(exact.hi) || (x == 0 && fabs(exact.hi) < 1e-20) ? 0 : HUGE_VAL;
  int exponent;
  frexp(exact.hi, &exponent);
  return ldexp(error, digits - exponent);
}

// c and s must be the real and the imaginary part of w(m), or of its conjugate
static void check(const ExactRoots& roots, int m, Scalar c, Scalar s, bool conjugate)
{
  const cdd    w     = roots.at(m);
  const double c_err = ulps(c, w.re), s_err = ulps(s, conjugate ? dd_neg(w.im) : w.im);
  const double err = c_err > s_err ? c_err : s_err;
  if (err > worst) worst = err;
  if (err <= max_ulps) return;  // false for a NaN
  if (++errors <= 10)
    printf("N %d, m %d: (%.17g, %.17g) instead of (%.17g, %.17g)\n", roots.N, m, double(c),
           double(s), w.re.hi, conjugate ? -w.im.hi : w.im.hi);
}

// the twiddles between the lanes, as the comment of lane_twiddles describes them
static void check_lanes(const ExactRoots& roots, int lanes, int Ncvec, const Scalar* e)
{
  for (int k = 0; k < Ncvec; ++k)
    for (int m = 1; m < lanes; ++m) {
      const int c = 2 * lanes * ((lanes - 1) * (k / lanes) + m - 1) + k % lanes;
      check(roots, m * k, e[c], e[c + lanes], true);
    }
}

// The twiddles of one pass, as the comment of pass_twiddles describes them. Returns where those of
// the next pass start.
static const Scalar* check_pass(const ExactRoots& roots, int lanes, bool real, int ip, int l1,
                                int ido, const Scalar* wa)
{
  if (!real && ip == 8 && ido > 1) {  // the 7 twiddles of an element follow each other
    for (int i = 0; i < ido; ++i)
      for (int j = 1; j < 8; ++j, wa += 2)
        check(roots, i * j * l1 * lanes, wa[0], wa[1], false);
    return wa;
  }
  for (int j = 1; j < ip; ++j) {
    for (int i = real ? 1 : 0; i < (real ? (ido + 1) / 2 : ido); ++i) {
      const Scalar* pair = wa + 2 * (real ? i - 1 : i);
      check(roots, i * j * l1 * lanes, pair[0], pair[1], false);
    }
    wa += real ? ido : 2 * ido;
  }
  return wa;
}

// setup_twiddles() for a layout that this build need not have. The complex transform begins with
// `eights` passes of radix 8, as Split::split_factors() can choose them.
template <int Lanes, bool HasReal = true>
static void test_functions(const ExactRoots& roots, bool real, size_t six_max, int eights = 0)
{
  using L         = TestLayout<Lanes, HasReal>;
  const int N     = roots.N;
  const int n     = N / Lanes;
  const int elem  = real ? 1 : 2;
  const int Ncvec = n * elem / 2;
  if (N % ((real ? 2 : 1) * Lanes * Lanes) != 0) return;

  if (n % (1 << 3 * eights) != 0) return;
  Factors factors = real ? factorize_real<L>(n, six_max) : factorize_complex<L>(n >> 3 * eights);
  for (int k = 0; k < eights; ++k) factors.prepend_eight();

  // The address sanitizer sees an access after the end. What no function writes is not a number.
  const size_t size   = size_t(N) * elem;
  Scalar*      memory = static_cast<Scalar*>(malloc(size * sizeof(Scalar)));
  if (!memory) abort();
  for (size_t i = 0; i < size; ++i) memory[i] = Scalar(NAN);
  Scalar* wa = memory + 2 * Ncvec * (Lanes - 1);
  setup_twiddles<L>(N, factors, elem, memory, wa);

  check_lanes(roots, Lanes, Ncvec, memory);
  const Scalar* next = wa;
  factors.for_each_pass(
      [&](int ip, int l1, int ido) { next = check_pass(roots, Lanes, real, ip, l1, ido, next); });
  free(memory);
}

template <class L> static void test_setup(const ExactRoots& roots, const Setup<L>& setup)
{
  const bool real = setup.transform == PFFFT_REAL;
  check_lanes(roots, L::lanes, L::lanes == 1 ? 0 : setup.Ncvec, reinterpret_cast<const Scalar*>(setup.e));
  int l1 = 1;  // In a split transform, the l1 of a pass is that in its block.
  for (const Pass* pass = setup.plan.first(); pass != setup.plan.end(); ++pass) {
    check_pass(roots, L::lanes, real, pass->ip, l1, pass->ido, pass->wa);
    l1 *= pass->ip;
  }
  if (l1 != roots.N / L::lanes) {
    printf("N %d: the product of the radices is %d\n", roots.N, l1);
    ++errors;
  }
}

static void test_setups(const ExactRoots& roots, pffft_transform_t transform)
{
  if (!is_valid_size(roots.N, transform)) return;
  // bit 0: no radix 6 in real transforms, no eight lanes; bit 1: split; bit 2: radix 8 first
  for (int options = 0; options < 8; ++options) {
    pffft_tuning_t tuning;
    PF_VNAME(default_tuning)(&tuning, sizeof tuning);
    tuning.radix6_max               = options & 1 ? 0 : size_t(-1);
    tuning.split_max_real           = options & 2 ? 1024 : size_t(-1);
    tuning.split_max_complex        = tuning.split_max_real;
    tuning.eight_lanes_max_complex  = options & 1 ? 0 : size_t(-1);
    tuning.split_radix8_min_complex = options & 4 ? 0 : size_t(-1);
    SETUP_STRUCT* setup             = make_setup(roots.N, transform, tuning);
    if (!setup) {
      printf("N %d: no setup\n", roots.N);
      ++errors;
      continue;
    }
    if (eight_lanes(setup)) test_setup(roots, *EightApi::as_setup(setup));
    else test_setup(roots, *MainApi::as_setup(setup));
    PF_VNAME(destroy_setup)(setup);
  }
}

static void test_length(int N)
{
  const ExactRoots roots(N);
  for (int real = 0; real <= 1; ++real) {
    for (int six = 0; six <= real; ++six) {
      const size_t six_max = six ? size_t(-1) : 0;
      test_functions<1>(roots, real != 0, six_max);
      test_functions<4>(roots, real != 0, six_max);
      test_functions<8>(roots, real != 0, six_max);
      if (!real) test_functions<8, false>(roots, false, six_max);
      for (int eights = 1; !real && eights <= 2; ++eights) {
        test_functions<4>(roots, false, six_max, eights);
        test_functions<8>(roots, false, six_max, eights);
      }
    }
    test_setups(roots, real ? PFFFT_REAL : PFFFT_COMPLEX);
  }
}

int main()
{
  // every length with no prime factor above 5, then long ones: powers of each factor (3 and 5 only
  // for one lane, because the others need multiples of 16), and all factors together
  int lengths = 0;
  for (int N = 1; N <= 2048; ++N) {
    int rest = N;
    divide_out(rest, 2);
    divide_out(rest, 3);
    divide_out(rest, 5);
    if (rest != 1) continue;
    test_length(N);
    ++lengths;
  }
  const int long_lengths[] = {6561, 12800, 15625, 31250, 32768, 46656, 57600, 80000, 131072};
  for (int N : long_lengths) {
    test_length(N);
    ++lengths;
  }
  printf("%d lengths, the largest error of a twiddle is %.5f ulp\n", lengths, worst);
  printf("%s\n", errors ? "FAILED" : "passed");
  return errors ? 1 : 0;
}
