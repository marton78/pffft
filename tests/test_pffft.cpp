/*
  Copyright (c) 2013  Julien Pommier ( pommier@modartt.com )
  Copyright (c) 2020  Dario Mambro ( dario.mambro@gmail.com )
  Copyright (c) 2020  Hayati Ayguen ( h_ayguen@web.de )

  Tests of pffft's C++ wrapper (pffft.hpp): test_pffft_cpp and
  test_pffft_cpp_11 (C++11), built by tests/CMakeLists.txt and run by
  ctest. Transforms of sine signals through pffft::Fft<T>, checked against
  the spectrum they should give, the wrapper's convolutions, and its
  tuning. benchmarks/accuracy.py measures the errors against an exact DFT
  (docs/accuracy.md).

 */

#include "pffft/pffft.hpp"

#include <algorithm>
#include <limits>
#include <assert.h>
#include <cmath>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if PFFFT_HPP_CXX11
#include <type_traits>
#include <utility>
#endif

/* math.h of strict C++ need not have M_PI */
#ifndef M_PI
  #define M_PI    3.14159265358979323846  /* pi */
#endif

/* maximum allowed phase error in degree */
#define DEG_ERR_LIMIT 1E-4

/* maximum allowed magnitude error in amplitude (of 1.0 or 1.1) */
#define MAG_ERR_LIMIT 1E-6

#define PRINT_SPEC 0

// --variant=K: every Fft runs the K-th SIMD variant built in (0: the default)
static int g_variant = 0;

// the variant that the Ffts of type T run: --variant's, or the default (0)
// where T has fewer variants (on 32-bit Arm, double has one) or this CPU
// cannot run T's variant K
template<typename T>
int
testVariant()
{
  if (!g_variant || !pffft::Fft<T>::variant_name(g_variant))
    return 0;
  pffft::Tuning t = pffft::Fft<T>::defaultTuning();
  t.variant = g_variant;
  return pffft::Fft<T>(64, t).isValid() ? g_variant : 0;
}

// the tuning of every Fft of the tests: the default one, with --variant's variant
template<typename T>
pffft::Tuning
testTuning()
{
  pffft::Tuning t = pffft::Fft<T>::defaultTuning();
  if (testVariant<T>())
    t.variant = testVariant<T>();
  return t;
}

// --variant=K for the Ffts of type T: 1 if T has variant K, 0 if not. Prints
// the variant that they run, and sets *runs if it is variant K
template<typename T>
int
probeVariant(int* runs)
{
  typedef pffft::Fft<T> Probe;
  const char* name = Probe::variant_name(g_variant);
  if (!name)
    return 0;
  if (testVariant<T>())
    *runs = 1;
  else
    printf("--variant=%d: this CPU cannot run %s\n", g_variant, name);
  Probe probe(64, testTuning<T>());
  printf("SIMD variant %d (%s): %s\n", g_variant, sizeof(T) == 4 ? "float" : "double", probe.variant_in_use());
  return 1;
}

#define PWR2LOG(PWR) ((PWR) < 1E-30 ? 10.0 * log10(1E-30) : 10.0 * log10(PWR))

template<typename T>
bool
Ttest(int N, bool useOrdered)
{
  typedef pffft::Fft<T> Fft;
  typedef typename pffft::Fft<T>::Scalar  FftScalar;
  typedef typename Fft::Complex FftComplex;

  const bool cplx = pffft::Fft<T>::isComplexTransform();
  const double EXPECTED_DYN_RANGE = Fft::isDoubleScalar() ? 215.0 : 140.0;

  assert(Fft::isPowerOfTwo(N));

  Fft fft(N, testTuning<T>());  // instantiate and prepareLength() for length N
  if (testVariant<T>() && (!fft.isValid() || strcmp(fft.variant_in_use(), Fft::variant_name(testVariant<T>())) != 0)) {
    printf("N=%d does not run the forced SIMD variant %s\n", N, Fft::variant_name(testVariant<T>()));
    return true;
  }

#if __cplusplus >= 201103L || (defined(_MSC_VER) && _MSC_VER >= 1900)

  // possible ways to declare/instatiate aligned vectors with C++11
  //   some lines require a typedef of above
  auto X = fft.valueVector();                    // for X = input vector
  pffft::AlignedVector<typename Fft::Complex> Y = fft.spectrumVector();  // for Y = forward(X)
  pffft::AlignedVector<FftScalar> R = fft.internalLayoutVector(); // for R = forwardInternalLayout(X)
  pffft::AlignedVector<T> Z = fft.valueVector(); // for Z = inverse(Y) = inverse( forward(X) )
                                                 //  or Z = inverseInternalLayout(R)
#else

  // possible ways to declare/instatiate aligned vectors with C++98
  pffft::AlignedVector<T> X = fft.valueVector();     // for X = input vector
  pffft::AlignedVector<FftComplex>   Y = fft.spectrumVector();  // for Y = forward(X)
  pffft::AlignedVector<typename Fft::Scalar>  R = fft.internalLayoutVector(); // for R = forwardInternalLayout(X)
  pffft::AlignedVector<T> Z = fft.valueVector();     // for Z = inverse(Y) = inverse( forward(X) )
                                                     //  or Z = inverseInternalLayout(R)
#endif

  // work with complex - without the capabilities of a higher c++ standard
  FftScalar* Xs = reinterpret_cast<FftScalar*>(X.data()); // for X = input vector
  FftScalar* Ys = reinterpret_cast<FftScalar*>(Y.data()); // for Y = forward(X)
  FftScalar* Zs = reinterpret_cast<FftScalar*>(Z.data()); // for Z = inverse(Y) = inverse( forward(X) )

  int k, j, m, iter, kmaxOther = -1;
  bool retError = false;
  double freq, dPhi, phi, phi0;
  double pwr, pwrCar, pwrOther, err, errSum, mag, expextedMag;
  double amp = 1.0;

  for (k = m = 0; k < (cplx ? N : (1 + N / 2)); k += N / 16, ++m) {
    amp = ((m % 3) == 0) ? 1.0F : 1.1F;
    freq = (k < N / 2) ? ((double)k / N) : ((double)(k - N) / N);
    dPhi = 2.0 * M_PI * freq;
    if (dPhi < 0.0)
      dPhi += 2.0 * M_PI;

    iter = -1;
    while (1) {
      ++iter;

      if (iter)
        printf("bin %d: dphi = %f for freq %f\n", k, dPhi, freq);

      /* generate cosine carrier as time signal - start at defined phase phi0 */
      phi = phi0 =
        (m % 4) * 0.125 * M_PI; /* have phi0 < 90 deg to be normalized */
      for (j = 0; j < N; ++j) {
        if (cplx) {
          Xs[2 * j] = (FftScalar)( amp * cos(phi) );     /* real part */
          Xs[2 * j + 1] = (FftScalar)( amp * sin(phi) ); /* imag part */
        } else
          Xs[j] = (FftScalar)( amp * cos(phi) ); /* only real part */

        /* phase increment .. stay normalized - cos()/sin() might degrade! */
        phi += dPhi;
        if (phi >= M_PI)
          phi -= 2.0 * M_PI;
      }

      /* forward transform from X --> Y  .. using work buffer W */
      if (useOrdered)
        fft.forward(X, Y);
      else {
        fft.forwardToInternalLayout(X, R); /* use R for reordering */
        fft.reorderSpectrum(R, Y); /* have canonical order in Y[] for power calculations */
      }

      pwrOther = -1.0;
      pwrCar = 0;

      /* for positive frequencies: 0 to 0.5 * samplerate */
      /* and also for negative frequencies: -0.5 * samplerate to 0 */
      for (j = 0; j < (cplx ? N : (1 + N / 2)); ++j) {
        if (!cplx && !j) /* special treatment for DC for real input */
          pwr = Ys[j] * Ys[j];
        else if (!cplx && j == N / 2) /* treat 0.5 * samplerate */
          pwr = Ys[1] *
                Ys[1]; /* despite j (for freq calculation) we have index 1 */
        else
          pwr = Ys[2 * j] * Ys[2 * j] + Ys[2 * j + 1] * Ys[2 * j + 1];
        if (iter || PRINT_SPEC)
          printf("%s fft %d:  pwr[j = %d] = %g == %f dB\n",
                 (cplx ? "cplx" : "real"),
                 N,
                 j,
                 pwr,
                 PWR2LOG(pwr));
        if (k == j)
          pwrCar = pwr;
        else if (pwr > pwrOther) {
          pwrOther = pwr;
          kmaxOther = j;
        }
      }

      /* !(a >= b), here and below, is also true for NaN, a < b is not */
      if (!(PWR2LOG(pwrCar) - PWR2LOG(pwrOther) >= EXPECTED_DYN_RANGE)) {
        printf("%s fft %d amp %f iter %d:\n",
               (cplx ? "cplx" : "real"),
               N,
               amp,
               iter);
        printf("  carrier power  at bin %d: %g == %f dB\n",
               k,
               pwrCar,
               PWR2LOG(pwrCar));
        printf("  carrier mag || at bin %d: %g\n", k, sqrt(pwrCar));
        printf("  max other pwr  at bin %d: %g == %f dB\n",
               kmaxOther,
               pwrOther,
               PWR2LOG(pwrOther));
        printf("  dynamic range: %f dB\n\n",
               PWR2LOG(pwrCar) - PWR2LOG(pwrOther));
        retError = true;
        if (iter == 0)
          continue;
      }

      if (k > 0 && k != N / 2) {
        phi = atan2(Ys[2 * k + 1], Ys[2 * k]);
        if (!(fabs(phi - phi0) <= DEG_ERR_LIMIT * M_PI / 180.0)) {
          retError = true;
          printf("%s fft %d  bin %d amp %f : phase mismatch! phase = %f deg   "
                 "expected = %f deg\n",
                 (cplx ? "cplx" : "real"),
                 N,
                 k,
                 amp,
                 phi * 180.0 / M_PI,
                 phi0 * 180.0 / M_PI);
        }
      }

      expextedMag = cplx ? amp : ((k == 0 || k == N / 2) ? amp : (amp / 2));
      mag = sqrt(pwrCar) / N;
      if (!(fabs(mag - expextedMag) <= MAG_ERR_LIMIT)) {
        retError = true;
        printf("%s fft %d  bin %d amp %f : mag = %g   expected = %g\n",
               (cplx ? "cplx" : "real"),
               N,
               k,
               amp,
               mag,
               expextedMag);
      }

      /* now convert spectrum back */
      if (useOrdered)
        fft.inverse(Y, Z);
      else
        fft.inverseFromInternalLayout(R, Z); /* inverse() from internal Layout */

      errSum = 0.0;
      for (j = 0; j < (cplx ? (2 * N) : N); ++j) {
        /* scale back */
        Zs[j] /= N;
        /* square sum errors over real (and imag parts) */
        err = (Xs[j] - Zs[j]) * (Xs[j] - Zs[j]);
        errSum += err;
      }

      if (!(errSum <= N * 1E-7)) {
        retError = true;
        printf("%s fft %d  bin %d : inverse FFT doesn't match original signal! "
               "errSum = %g ; mean err = %g\n",
               (cplx ? "cplx" : "real"),
               N,
               k,
               errSum,
               errSum / N);
      }

      break;
    }
  }

  // using the std::vector<> base classes .. no need for alignedFree() for X, Y, Z and R

  return retError;
}

// COMPLEX setups must reject the zero-phase operations. Kept in its own
// helper so the body is fully instantiable for complex value types too --
// a combined test function's real-only tail would fail to type-check and
// make the whole instantiation (and with it this coverage) impossible.
template<typename T>
bool
ZPRejectTest(int N)
{
  typedef pffft::Fft<T> Fft;
  typedef typename Fft::Scalar FftScalar;

  Fft fft(N, testTuning<T>());
  pffft::AlignedVector<FftScalar> A = fft.internalLayoutVector();
  pffft::AlignedVector<FftScalar> B = fft.internalLayoutVector();

  // REAL setups must accept (return 0), COMPLEX setups must reject
  // (nonzero): the functions are documented REAL-only.
  const bool expectReject = Fft::isComplexTransform();
  const int rc1 = fft.zconvertZP(A, B, FftScalar(1));
  if ((rc1 == 0) == expectReject) {
    printf("zp wrapper: zconvertZP %s a %s setup\n",
           (rc1 == 0 ? "accepted" : "rejected"),
           (expectReject ? "COMPLEX" : "REAL"));
    return true;
  }
  const int rc2 = fft.convolveZP(A, A, B);
  if ((rc2 == 0) == expectReject) {
    printf("zp wrapper: convolveZP %s a %s setup\n",
           (rc2 == 0 ? "accepted" : "rejected"),
           (expectReject ? "COMPLEX" : "REAL"));
    return true;
  }
  return false;
}

// exercise the public wrapper surface for the unscaled and zero-phase
// convolutions of Fft<T>: unscaled convolve must match
// convolve(.., 1.0), the zero-phase path must reproduce a time-domain
// circular convolution, and COMPLEX setups must reject zp conversion.
template<typename T>
bool
ZPtest(int N)
{
  typedef pffft::Fft<T> Fft;
  typedef typename Fft::Scalar FftScalar;

  Fft fft(N, testTuning<T>());

  pffft::AlignedVector<T> X = fft.valueVector();
  pffft::AlignedVector<FftScalar> SX = fft.internalLayoutVector();
  pffft::AlignedVector<FftScalar> W = fft.internalLayoutVector();
  pffft::AlignedVector<FftScalar> HZP = fft.internalLayoutVector();
  pffft::AlignedVector<FftScalar> C1 = fft.internalLayoutVector();
  pffft::AlignedVector<FftScalar> C2 = fft.internalLayoutVector();
  pffft::AlignedVector<T> Y = fft.valueVector();

  int j, k;
  bool retError = false;

  for (j = 0; j < N; ++j) {
    X[j] = T(0.5 * sin(0.37 * j) + 0.25 * cos(1.71 * j + 0.3));
    W[j] = FftScalar(0);
  }
  const FftScalar ht[9] = { FftScalar(0.03), FftScalar(-0.10), FftScalar(0.25),
                            FftScalar(0.75), FftScalar(1.0),  FftScalar(0.75),
                            FftScalar(0.25), FftScalar(-0.10), FftScalar(0.03) };
  for (j = 0; j <= 4; ++j) W[j] = ht[4 + j];
  for (j = 1; j <= 4; ++j) W[N - j] = ht[4 - j];

  fft.forwardToInternalLayout(X.data(), SX.data());
  fft.forwardToInternalLayout(reinterpret_cast<const T*>(W.data()), W.data());

  if (fft.zconvertZP(W, HZP, FftScalar(1)) != 0) {
    printf("zp wrapper: zconvertZP failed on a REAL setup\n");
    return true;
  }

  // unscaled public convolve must equal scaled-by-1
  fft.convolve(SX.data(), HZP.data(), C1.data(), FftScalar(1));
  fft.convolve(SX.data(), HZP.data(), C2.data());
  const int layoutSize = fft.getInternalLayoutSize();
  for (j = 0; j < layoutSize; ++j)
    if (C1[j] != C2[j]) {
      printf("zp wrapper: unscaled convolve differs from scaling=1 at %d\n", j);
      retError = true;
      break;
    }

  if (fft.convolveZP(SX, HZP, C1)) {
    printf("zp wrapper: convolveZP failed on a REAL setup\n");
    return true;
  }
  fft.inverseFromInternalLayout(C1.data(), Y.data());

  for (j = 0; j < N; ++j) {
    double ref = 0;
    for (k = -4; k <= 4; ++k)
      ref += double(ht[4 + k]) * double(X[(j - k + N) % N]);
    if (!(std::abs(double(Y[j]) - ref) <= 1e-3)) {
      printf("zp wrapper: circular convolution mismatch at %d : %g vs %g\n",
             j, double(Y[j]), ref);
      retError = true;
      break;
    }
  }
  return retError;
}

// convolveAccumulate() must exist for every value type and agree with
// convolve(): accumulating a*b*0.25 twice into zeros gives a*b*0.5.
template<typename T>
bool
AccumulateTest(int N)
{
  typedef pffft::Fft<T> Fft;
  typedef typename Fft::Scalar FftScalar;

  Fft fft(N, testTuning<T>());
  pffft::AlignedVector<T> X = fft.valueVector();
  pffft::AlignedVector<T> Y = fft.valueVector();
  pffft::AlignedVector<FftScalar> A = fft.internalLayoutVector();
  pffft::AlignedVector<FftScalar> B = fft.internalLayoutVector();
  pffft::AlignedVector<FftScalar> ACC = fft.internalLayoutVector();
  pffft::AlignedVector<FftScalar> REF = fft.internalLayoutVector();
  const int layoutSize = fft.getInternalLayoutSize();
  int j;

  FftScalar* x = reinterpret_cast<FftScalar*>(X.data());
  FftScalar* y = reinterpret_cast<FftScalar*>(Y.data());
  for (j = 0; j < layoutSize; ++j) {
    x[j] = FftScalar(0.5 * sin(0.37 * j) + 0.25 * cos(1.71 * j + 0.3));
    y[j] = FftScalar(0.3 * cos(0.11 * j) - 0.2 * sin(2.3 * j + 0.7));
    ACC[j] = FftScalar(0);
  }
  fft.forwardToInternalLayout(X.data(), A.data());
  fft.forwardToInternalLayout(Y.data(), B.data());

  fft.convolve(A.data(), B.data(), REF.data(), FftScalar(0.5));
  fft.convolveAccumulate(A.data(), B.data(), ACC.data(), FftScalar(0.25));
  fft.convolveAccumulate(A.data(), B.data(), ACC.data(), FftScalar(0.25));

  // the tolerance scales with the reference, so a non-finite reference
  // bin would make it infinite (or NaN) and let anything pass: reject it.
  // !(r <= max) is true for both infinity and NaN.
  double maxRef = 0;
  for (j = 0; j < layoutSize; ++j) {
    const double r = std::abs(double(REF[j]));
    if (!(r <= std::numeric_limits<double>::max())) {
      printf("convolveAccumulate (%s): convolve gives non-finite bin %d: %g\n",
             (Fft::isComplexTransform() ? "complex" : "real"),
             j, double(REF[j]));
      return true;
    }
    maxRef = std::max(maxRef, r);
  }
  const double tolerance = 1e-5 * maxRef;

  // !(err <= tolerance) rather than err > tolerance, so that a NaN in
  // either result fails the test instead of slipping through
  for (j = 0; j < layoutSize; ++j) {
    const double err = std::abs(double(ACC[j]) - double(REF[j]));
    if (!(err <= tolerance)) {
      printf("convolveAccumulate (%s): bin %d is %g, convolve gives %g\n",
             (Fft::isComplexTransform() ? "complex" : "real"),
             j, double(ACC[j]), double(REF[j]));
      return true;
    }
  }
  return false;
}

#if PFFFT_HPP_CXX11
// Fft<T> owns a setup and (for large sizes) a heap work buffer: it must be
// move-only, and moved-from objects must not free what they gave away.
// Run under ASan (PFFFT_USE_DEBUG_ASAN) to catch double frees.
template<typename T>
bool
MoveTest(int N)
{
  typedef pffft::Fft<T> Fft;
  typedef typename Fft::Complex FftComplex;

  static_assert(!std::is_copy_constructible<Fft>::value, "Fft must not be copyable");
  static_assert(!std::is_copy_assignable<Fft>::value, "Fft must not be copy-assignable");
  static_assert(std::is_nothrow_move_constructible<Fft>::value, "Fft must be nothrow-movable");
  static_assert(std::is_nothrow_move_assignable<Fft>::value, "Fft must be nothrow-move-assignable");

  Fft ref(N, testTuning<T>());
  pffft::AlignedVector<T> X = ref.valueVector();
  pffft::AlignedVector<FftComplex> Yref = ref.spectrumVector();
  pffft::AlignedVector<FftComplex> Y = ref.spectrumVector();
  for (int j = 0; j < N; ++j)
    X[j] = T(0.5 * sin(0.37 * j) + 0.25 * cos(1.71 * j + 0.3));
  ref.forward(X, Yref);

  // no reserve(): growth relocates the elements by move.
  // even entries use the heap work buffer, odd ones the stack.
  std::vector<Fft> ffts;
  for (int k = 0; k < 9; ++k)
    ffts.push_back(Fft(N, testTuning<T>(), (k % 2) ? N : N - 1));

  bool retError = false;
  for (size_t k = 0; k < ffts.size(); ++k) {
    if (!ffts[k].isValid() || ffts[k].getLength() != N) {
      printf("move: vector element %d invalid after relocation\n", int(k));
      return true;
    }
    ffts[k].forward(X, Y);
    if (memcmp(Y.data(), Yref.data(), Y.size() * sizeof(FftComplex))) {
      printf("move: vector element %d transforms differently\n", int(k));
      retError = true;
    }
  }

  // move construction leaves the source invalid but reusable
  Fft a(std::move(ffts[0]));
  if (!a.isValid() || ffts[0].isValid() || ffts[0].getLength() != 0) {
    printf("move: move construction left wrong validity\n");
    retError = true;
  }
  if (!ffts[0].prepareLength(N, testTuning<T>()) || !ffts[0].isValid()) {
    printf("move: moved-from Fft cannot be prepared again\n");
    retError = true;
  }

  // move assignment releases the target's own resources
  Fft b(2 * N, testTuning<T>(), 0);
  b = std::move(a);
  if (!b.isValid() || b.getLength() != N || a.isValid()) {
    printf("move: move assignment left wrong validity\n");
    retError = true;
  }
  b.forward(X, Y);
  if (memcmp(Y.data(), Yref.data(), Y.size() * sizeof(FftComplex))) {
    printf("move: move-assigned Fft transforms differently\n");
    retError = true;
  }
  return retError;
}
#endif

// Fft with a Tuning: the constructor and prepareLength() take it, and a
// setup split into blocks of 1 KiB gives the bits of the default one (the
// split transforms compute the same), both with four lanes (the eight-lane
// copy, which does not split, computes otherwise). Whether the tuning reached the setup
// does not show in the results: test_pffft --split and test_accuracy --split
// test the split transforms themselves.
template<typename T>
bool
TuningTest(int N)
{
  typedef pffft::Fft<T> Fft;
  typedef typename Fft::Complex FftComplex;

  pffft::Tuning base = testTuning<T>();
  if (base.size != sizeof(pffft::Tuning)) {
    printf("tuning: defaultTuning() has size %d\n", int(base.size));
    return true;
  }
  base.eight_lanes_max_complex = 0;
  pffft::Tuning tuning = base;
  tuning.split_max_real = tuning.split_max_complex = 1024;

  Fft ref(N, base), split(N, tuning), again(N, base);
  pffft::AlignedVector<T> X = ref.valueVector();
  pffft::AlignedVector<FftComplex> Yref = ref.spectrumVector();
  pffft::AlignedVector<FftComplex> Y = ref.spectrumVector();
  for (int j = 0; j < N; ++j)
    X[j] = T(0.5 * sin(0.37 * j) + 0.25 * cos(1.71 * j + 0.3));
  ref.forward(X, Yref);

  bool retError = false;
  if (!split.isValid() || !again.prepareLength(N, tuning) || !again.isValid()) {
    printf("tuning: no valid Fft with a tuning\n");
    return true;
  }
  split.forward(X, Y);
  if (memcmp(Y.data(), Yref.data(), Y.size() * sizeof(FftComplex))) {
    printf("tuning: the split Fft transforms differently\n");
    retError = true;
  }
  again.forward(X, Y);
  if (memcmp(Y.data(), Yref.data(), Y.size() * sizeof(FftComplex))) {
    printf("tuning: the re-prepared Fft transforms differently\n");
    retError = true;
  }
  return retError;
}

bool
test(int N, bool useComplex, bool useOrdered)
{
  if (useComplex) {
    return
#ifdef PFFFT_ENABLE_FLOAT
           Ttest< ::std::complex<float> >(N, useOrdered)
#endif
#if defined(PFFFT_ENABLE_FLOAT) && defined(PFFFT_ENABLE_DOUBLE)
        |
#endif
#ifdef PFFFT_ENABLE_DOUBLE
           Ttest< ::std::complex<double> >(N, useOrdered)
#endif
           ;
  } else {
    return
#ifdef PFFFT_ENABLE_FLOAT
           Ttest<float>(N, useOrdered)
#endif
#if defined(PFFFT_ENABLE_FLOAT) && defined(PFFFT_ENABLE_DOUBLE)
        |
#endif
#ifdef PFFFT_ENABLE_DOUBLE
           Ttest<double>(N, useOrdered)
#endif
           ;
  }
}

int
main(int argc, char** argv)
{
  int N, result, resN, resAll, k, resNextPw2, resIsPw2, resFFT;
  int resZP = 0;

  // --variant=K: the K-th SIMD variant built in; exits 77 (skipped) if this CPU
  // can run it in neither precision
  for (int i = 1; i < argc; ++i) {
    if (!strncmp(argv[i], "--variant=", 10) && atoi(argv[i] + 10) >= 1) {
      g_variant = atoi(argv[i] + 10);
    } else {
      fprintf(stderr, "unknown option %s\n", argv[i]);
      return 1;
    }
  }
  if (g_variant) {
    // each precision runs variant K, or its default if it has fewer or if this
    // CPU cannot run it
    int has = 0, runs = 0;
#ifdef PFFFT_ENABLE_FLOAT
    has += probeVariant<float>(&runs);
#endif
#ifdef PFFFT_ENABLE_DOUBLE
    has += probeVariant<double>(&runs);
#endif
    if (!has) {
      printf("--variant=%d: the build has no variant %d\n", g_variant, g_variant);
      return 1;
    }
    if (!runs)
      return 77;
  }

  // the size in bytes of so many elements overflows. As an int, their number is 8.
#ifdef PFFFT_ENABLE_FLOAT
  void* tooLarge = pffft::PFAlloc<float>().allocate(size_t(-1) / sizeof(float) + 9);
#else
  void* tooLarge = pffft::PFAlloc<double>().allocate(size_t(-1) / sizeof(double) + 9);
#endif
  if (tooLarge) {
    printf("PFAlloc: returned memory for a number of elements that is too large\n");
    return 1;
  }

  int inp_power_of_two[] = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 511, 512, 513 };
  int ref_power_of_two[] = { 1, 2, 4, 4, 8, 8, 8, 8, 16, 512, 512, 1024 };

  resNextPw2 = 0;
  resIsPw2 = 0;
  for (k = 0; k < (sizeof(inp_power_of_two) / sizeof(inp_power_of_two[0]));
       ++k) {
#ifdef PFFFT_ENABLE_FLOAT
    N = pffft::Fft<float>::nextPowerOfTwo(inp_power_of_two[k]);
#else
    N = pffft::Fft<double>::nextPowerOfTwo(inp_power_of_two[k]);
#endif
    if (N != ref_power_of_two[k]) {
      resNextPw2 = 1;
      printf("pffft_next_power_of_two(%d) does deliver %d, which is not "
             "reference result %d!\n",
             inp_power_of_two[k],
             N,
             ref_power_of_two[k]);
    }

#ifdef PFFFT_ENABLE_FLOAT
    result = pffft::Fft<float>::isPowerOfTwo(inp_power_of_two[k]);
#else
    result = pffft::Fft<double>::isPowerOfTwo(inp_power_of_two[k]);
#endif
    if (inp_power_of_two[k] == ref_power_of_two[k]) {
      if (!result) {
        resIsPw2 = 1;
        printf("pffft_is_power_of_two(%d) delivers false; expected true!\n",
               inp_power_of_two[k]);
      }
    } else {
      if (result) {
        resIsPw2 = 1;
        printf("pffft_is_power_of_two(%d) delivers true; expected false!\n",
               inp_power_of_two[k]);
      }
    }
  }
  if (!resNextPw2)
    printf("tests for pffft_next_power_of_two() succeeded successfully.\n");
  if (!resIsPw2)
    printf("tests for pffft_is_power_of_two() succeeded successfully.\n");

  resFFT = 0;
  for (N = 32; N <= 65536; N *= 2) {
    result = test(N, 1 /* cplx fft */, 1 /* useOrdered */);
    resN = result;
    resFFT |= result;

    result = test(N, 0 /* cplx fft */, 1 /* useOrdered */);
    resN |= result;
    resFFT |= result;

    result = test(N, 1 /* cplx fft */, 0 /* useOrdered */);
    resN |= result;
    resFFT |= result;

    result = test(N, 0 /* cplx fft */, 0 /* useOrdered */);
    resN |= result;
    resFFT |= result;

    if (!resN)
      printf("tests for size %d succeeded successfully.\n", N);
  }

  if (!resFFT)
    printf("all pffft transform tests (FORWARD/BACKWARD, REAL/COMPLEX, "
#ifdef PFFFT_ENABLE_FLOAT
           "float"
#endif
#if defined(PFFFT_ENABLE_FLOAT) && defined(PFFFT_ENABLE_DOUBLE)
            "/"
#endif
#ifdef PFFFT_ENABLE_DOUBLE
           "double"
#endif
           ") succeeded successfully.\n");

#ifdef PFFFT_ENABLE_FLOAT
  resZP |= ZPRejectTest<float>(64);
  resZP |= ZPRejectTest< ::std::complex<float> >(64);
  resZP |= ZPtest<float>(64);
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  resZP |= ZPRejectTest<double>(64);
  resZP |= ZPRejectTest< ::std::complex<double> >(64);
  resZP |= ZPtest<double>(64);
#endif
  if (!resZP)
    printf("zero-phase and unscaled convolve wrapper tests succeeded successfully.\n");

  int resAcc = 0;
#ifdef PFFFT_ENABLE_FLOAT
  resAcc |= AccumulateTest<float>(64);
  resAcc |= AccumulateTest< ::std::complex<float> >(64);
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  resAcc |= AccumulateTest<double>(64);
  resAcc |= AccumulateTest< ::std::complex<double> >(64);
#endif
  if (!resAcc)
    printf("convolveAccumulate wrapper tests succeeded successfully.\n");

  int resMove = 0;
#if PFFFT_HPP_CXX11
#ifdef PFFFT_ENABLE_FLOAT
  resMove |= MoveTest<float>(64);
  resMove |= MoveTest< ::std::complex<float> >(64);
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  resMove |= MoveTest<double>(64);
  resMove |= MoveTest< ::std::complex<double> >(64);
#endif
  if (!resMove)
    printf("Fft move semantics tests succeeded successfully.\n");
#endif

  int resTuning = 0;
#ifdef PFFFT_ENABLE_FLOAT
  resTuning |= TuningTest<float>(4096);
  resTuning |= TuningTest< ::std::complex<float> >(4096);
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  resTuning |= TuningTest<double>(4096);
  resTuning |= TuningTest< ::std::complex<double> >(4096);
#endif
  if (!resTuning)
    printf("Fft tuning tests succeeded successfully.\n");

  resAll = resNextPw2 | resIsPw2 | resFFT | resZP | resAcc | resMove | resTuning;
  if (!resAll)
    printf("all tests succeeded successfully.\n");
  else
    printf("there are failed tests!\n");

  return resAll;
}
