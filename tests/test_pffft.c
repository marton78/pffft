/*
  Copyright (c) 2013 Julien Pommier.

  Tests of pffft's C API in one precision: test_pffft_float and
  test_pffft_double, built by tests/CMakeLists.txt and run by ctest.

  - Transforms of sine signals, at powers of two and at lengths with
    factors 3 and 5, real and complex, ordered and unordered: the spectrum
    must have the expected dynamic range, phase and magnitude, and the
    backward transform must give the input back. The in-place transforms,
    and up to 16 KiB the transforms without a work array, must give the
    same bits as the out-of-place ones with one.
  - The convolutions (pffft_zconvolve_accumulate, the unscaled and the
    zero-phase ones), pffft_new_setup_tuned() and the size helpers.

  Options: --test-simd runs the SIMD self-test; --variant=N forces a SIMD
  variant; --split, --prefetch=, --whole-lines= and --level-sweeps= force
  the thresholds of the tuning.

  These checks are against the signal's own spectrum, not another FFT.
  benchmarks/accuracy.py measures the errors against an exact DFT
  (docs/accuracy.md).
 */

/* One source for both precisions: PF(name) is the function pffft_name in
   float and pffftd_name in double. */
#ifdef PFFFT_ENABLE_FLOAT
#include "pffft/pffft.h"

typedef float pffft_scalar;
typedef PFFFT_Setup setup_t;
#  define PF(name) pffft_##name
#  define PREC_NAME "float"
#  define VALIDATE_SIMD validate_pffft_simd_ex
#  define VALIDATE_SIMD_VARIANT validate_pffft_simd_variant_ex
#else
#include "pffft/pffft_double.h"

typedef double pffft_scalar;
typedef PFFFTD_Setup setup_t;
#  define PF(name) pffftd_##name
#  define PREC_NAME "double"
#  define VALIDATE_SIMD validate_pffftd_simd_ex
#  define VALIDATE_SIMD_VARIANT validate_pffftd_simd_variant_ex
#endif

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <assert.h>
#include <string.h>

/* The tuning of every setup, set by the options --split, --prefetch= and
   --variant=; NULL: pffft_new_setup() with the default thresholds. */
static const pffft_tuning_t *g_tuning = NULL;
/* the SIMD variant that --variant= forces (its name), which every setup must run */
static const char *g_variant = NULL;
/* --eight-lanes: see test_eight_lanes() */
static int g_expect_eight_lanes = 0;
/* --eight-lanes and --split-radix8: see test_split_radix8() */
static int g_expect_split_radix8 = 0;
#define TEST_NEW_SETUP(N, kind) \
  (g_tuning ? PF(new_setup_tuned)(N, kind, g_tuning) : PF(new_setup)(N, kind))

/* math.h of strict C99 need not have M_PI */
#ifndef M_PI
  #define M_PI    3.14159265358979323846  /* pi */
#endif

/* EXPECTED_DYN_RANGE in dB:
 * single precision float has 24 bits mantissa
 * => 24 Bits * 6 dB = 144 dB
 * allow a few dB tolerance
 *
 * Sizes with factors 3 or 5 need more, inexact twiddle multiplies per
 * output than powers of two, so allow 8 dB less there in float.
 */
#ifdef PFFFT_ENABLE_FLOAT
#define EXPECTED_DYN_RANGE  140.0
#define EXPECTED_DYN_RANGE_NON_POW2  132.0
#define EPSILON  FLT_EPSILON
#else
#define EXPECTED_DYN_RANGE  215.0
#define EXPECTED_DYN_RANGE_NON_POW2  215.0
#define EPSILON  DBL_EPSILON
#endif

/* maximum allowed phase error in degree */
#define DEG_ERR_LIMIT   1E-4

/* maximum allowed magnitude error in amplitude (of 1.0 or 1.1) */
#define MAG_ERR_LIMIT  1E-6


#define PRINT_SPEC  0

#define PWR2LOG(PWR)  ( (PWR) < 1E-30 ? 10.0*log10(1E-30) : 10.0*log10(PWR) )



/* the largest array for which test() also runs the transforms without a
   work array, which then put one of that size on the stack */
#define NULL_WORK_MAX_BYTES 16384

int test(int N, int cplx, int useOrdered) {
  int Nfloat = (cplx ? N*2 : N);
  pffft_scalar *X = PF(aligned_malloc)((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *Y = PF(aligned_malloc)((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *R = PF(aligned_malloc)((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *Z = PF(aligned_malloc)((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *I = PF(aligned_malloc)((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *W = PF(aligned_malloc)((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar amp = (pffft_scalar)1.0;
  double freq, dPhi, phi, phi0;
  double pwr, pwrCar, pwrOther, err, errSum, mag, expextedMag;
  int k, j, m, iter, kmaxOther = -1, retError = 0;
  int step = N/16;
  const double expectedDynRange = ( N & (N-1) ) ? EXPECTED_DYN_RANGE_NON_POW2 : EXPECTED_DYN_RANGE;

  assert( PF(is_valid_size)(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL) );
  setup_t *s = TEST_NEW_SETUP(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL);
  assert(s);
  if (!s) {
    printf("Error setting up PFFFT!\n");
    return 1;
  }
  if (g_variant && strcmp(PF(variant_in_use)(s), g_variant) != 0) {
    printf("the setup of N=%d runs %s, not the forced %s\n", N, PF(variant_in_use)(s), g_variant);
    return 1;
  }

  /* bins k = m*N/16 make the test signal 16-periodic, so every butterfly
     whose input span is a multiple of 16 sees identical inputs and the
     radix-3/5 codelets' outputs are zero no matter what their twiddle
     constants are. For non-power-of-two N use a step coprime to N (full
     period, every pass sees distinct inputs). Powers of two keep N/16,
     which also visits the DC and Nyquist bins. Below N = 32 that would
     give a step of 0 or less: there, every bin (step 1). */
  if ( step < 1 )
    step = 1;
  if ( N & (N-1) ) {
    int a, b;
    if ( step < 2 )
      step = 2;  /* the loop below starts with --step */
    do {
      --step;
      for ( a = step, b = N; b; ) { int t = a % b; a = b; b = t; }  /* a = gcd(step, N) */
    } while ( a != 1 );
  }

  for ( k = m = 0; k < (cplx? N : (1 + N/2) ); k += step, ++m )
  {
    amp = (pffft_scalar)( ( (m % 3) == 0 ) ? 1.0 : 1.1 );
    freq = (k < N/2) ? ((double)k / N) : ((double)(k-N) / N);
    dPhi = 2.0 * M_PI * freq;
    if ( dPhi < 0.0 )
      dPhi += 2.0 * M_PI;

    iter = -1;
    while (1)
    {
      ++iter;

      if (iter)
        printf("bin %d: dphi = %f for freq %f\n", k, dPhi, freq);

      /* generate cosine carrier as time signal - start at defined phase phi0 */
      phi = phi0 = (m % 4) * 0.125 * M_PI;  /* have phi0 < 90 deg to be normalized */
      for ( j = 0; j < N; ++j )
      {
        if (cplx) {
          X[2*j] = amp * (pffft_scalar)cos(phi);  /* real part */
          X[2*j+1] = amp * (pffft_scalar)sin(phi);  /* imag part */
        }
        else
          X[j] = amp * (pffft_scalar)cos(phi);  /* only real part */

        /* phase increment .. stay normalized - cos()/sin() might degrade! */
        phi += dPhi;
        if ( phi >= M_PI )
          phi -= 2.0 * M_PI;
      }

      /* forward transform from X --> Y  .. using work buffer W */
      if ( useOrdered )
        PF(transform_ordered)(s, X, Y, W, PFFFT_FORWARD );
      else
      {
        PF(transform)(s, X, R, W, PFFFT_FORWARD );  /* use R for reordering */
        PF(zreorder)(s, R, Y, PFFFT_FORWARD ); /* reorder into Y[] for power calculations */
      }

      /* without a work array the transform puts one on the stack: it
         must match the one with W bit-exactly (short lengths only, to
         keep within small stacks) */
      if ( (size_t)Nfloat * sizeof(pffft_scalar) <= NULL_WORK_MAX_BYTES ) {
#ifdef PFFFT_ENABLE_FLOAT
        if ( useOrdered ) pffft_transform_ordered(s, X, I, NULL, PFFFT_FORWARD );
        else              pffft_transform(s, X, I, NULL, PFFFT_FORWARD );
#else
        if ( useOrdered ) pffftd_transform_ordered(s, X, I, NULL, PFFFT_FORWARD );
        else              pffftd_transform(s, X, I, NULL, PFFFT_FORWARD );
#endif
        if ( memcmp(I, useOrdered ? Y : R, (size_t)Nfloat * sizeof(pffft_scalar)) != 0 ) {
          retError = 1;
          printf("%s fft %d  bin %d : forward transform without work array differs!\n", (cplx ? "cplx":"real"), N, k);
        }
      }

      /* "input and output may alias": the in-place forward transform
         must match the out-of-place one bit-exactly */
      memcpy(I, X, (size_t)Nfloat * sizeof(pffft_scalar));
      if ( useOrdered ) PF(transform_ordered)(s, I, I, W, PFFFT_FORWARD );
      else              PF(transform)(s, I, I, W, PFFFT_FORWARD );
      if ( memcmp(I, useOrdered ? Y : R, (size_t)Nfloat * sizeof(pffft_scalar)) != 0 ) {
        retError = 1;
        printf("%s fft %d  bin %d : in-place forward transform differs from out-of-place!\n", (cplx ? "cplx":"real"), N, k);
      }

      /* in place and without a work array */
      if ( (size_t)Nfloat * sizeof(pffft_scalar) <= NULL_WORK_MAX_BYTES ) {
        memcpy(I, X, (size_t)Nfloat * sizeof(pffft_scalar));
#ifdef PFFFT_ENABLE_FLOAT
        if ( useOrdered ) pffft_transform_ordered(s, I, I, NULL, PFFFT_FORWARD );
        else              pffft_transform(s, I, I, NULL, PFFFT_FORWARD );
#else
        if ( useOrdered ) pffftd_transform_ordered(s, I, I, NULL, PFFFT_FORWARD );
        else              pffftd_transform(s, I, I, NULL, PFFFT_FORWARD );
#endif
        if ( memcmp(I, useOrdered ? Y : R, (size_t)Nfloat * sizeof(pffft_scalar)) != 0 ) {
          retError = 1;
          printf("%s fft %d  bin %d : in-place forward transform without work array differs!\n", (cplx ? "cplx":"real"), N, k);
        }
      }

      pwrOther = -1.0;
      pwrCar = 0;


      /* for positive frequencies: 0 to 0.5 * samplerate */
      /* and also for negative frequencies: -0.5 * samplerate to 0 */
      for ( j = 0; j < ( cplx ? N : (1 + N/2) ); ++j )
      {
        if (!cplx && !j)  /* special treatment for DC for real input */
          pwr = Y[j]*Y[j];
        else if (!cplx && j == N/2)  /* treat 0.5 * samplerate */
          pwr = Y[1] * Y[1];  /* despite j (for freq calculation) we have index 1 */
        else
          pwr = Y[2*j] * Y[2*j] + Y[2*j+1] * Y[2*j+1];
        if (iter || PRINT_SPEC)
          printf("%s fft %d:  pwr[j = %d] = %g == %f dB\n", (cplx ? "cplx":"real"), N, j, pwr, PWR2LOG(pwr) );
        if (k == j)
          pwrCar = pwr;
        else if ( pwr > pwrOther ) {
          pwrOther = pwr;
          kmaxOther = j;
        }
      }

      /* !(a >= b), here and below, is also true for NaN, a < b is not */
      if ( !(PWR2LOG(pwrCar) - PWR2LOG(pwrOther) >= expectedDynRange) ) {
        printf("%s fft %d amp %f iter %d:\n", (cplx ? "cplx":"real"), N, amp, iter);
        printf("  carrier power  at bin %d: %g == %f dB\n", k, pwrCar, PWR2LOG(pwrCar) );
        printf("  carrier mag || at bin %d: %g\n", k, sqrt(pwrCar) );
        printf("  max other pwr  at bin %d: %g == %f dB\n", kmaxOther, pwrOther, PWR2LOG(pwrOther) );
        printf("  dynamic range: %f dB\n\n", PWR2LOG(pwrCar) - PWR2LOG(pwrOther) );
        retError = 1;
        if ( iter == 0 )
          continue;
      }

      if ( k > 0 && k != N/2 )
      {
        phi = atan2( Y[2*k+1], Y[2*k] );
        if ( !(fabs( phi - phi0) <= DEG_ERR_LIMIT * M_PI / 180.0) )
        {
        retError = 1;
        printf("%s fft %d  bin %d amp %f : phase mismatch! phase = %f deg   expected = %f deg\n",
            (cplx ? "cplx":"real"), N, k, amp, phi * 180.0 / M_PI, phi0 * 180.0 / M_PI );
        }
      }

      expextedMag = cplx ? amp : ( (k == 0 || k == N/2) ? amp : (amp/2) );
      mag = sqrt(pwrCar) / N;
      if ( !(fabs(mag - expextedMag) <= MAG_ERR_LIMIT) )
      {
        retError = 1;
        printf("%s fft %d  bin %d amp %f : mag = %g   expected = %g\n", (cplx ? "cplx":"real"), N, k, amp, mag, expextedMag );
      }


      /* now convert spectrum back */
      if (useOrdered)
        PF(transform_ordered)(s, Y, Z, W, PFFFT_BACKWARD);
      else
        PF(transform)(s, R, Z, W, PFFFT_BACKWARD);

      /* in-place backward transform (I holds the forward result) */
      if ( useOrdered ) PF(transform_ordered)(s, I, I, W, PFFFT_BACKWARD);
      else              PF(transform)(s, I, I, W, PFFFT_BACKWARD);
      if ( memcmp(I, Z, (size_t)Nfloat * sizeof(pffft_scalar)) != 0 ) {
        retError = 1;
        printf("%s fft %d  bin %d : in-place backward transform differs from out-of-place!\n", (cplx ? "cplx":"real"), N, k);
      }

      if ( (size_t)Nfloat * sizeof(pffft_scalar) <= NULL_WORK_MAX_BYTES ) {
#ifdef PFFFT_ENABLE_FLOAT
        if ( useOrdered ) pffft_transform_ordered(s, Y, I, NULL, PFFFT_BACKWARD);
        else              pffft_transform(s, R, I, NULL, PFFFT_BACKWARD);
#else
        if ( useOrdered ) pffftd_transform_ordered(s, Y, I, NULL, PFFFT_BACKWARD);
        else              pffftd_transform(s, R, I, NULL, PFFFT_BACKWARD);
#endif
        if ( memcmp(I, Z, (size_t)Nfloat * sizeof(pffft_scalar)) != 0 ) {
          retError = 1;
          printf("%s fft %d  bin %d : backward transform without work array differs!\n", (cplx ? "cplx":"real"), N, k);
        }
      }

      errSum = 0.0;
      for ( j = 0; j < (cplx ? (2*N) : N); ++j )
      {
        /* scale back */
        Z[j] /= N;
        /* square sum errors over real (and imag parts) */
        err = (X[j]-Z[j]) * (X[j]-Z[j]);
        errSum += err;
      }

      if ( !(errSum <= N * 1E-7) )
      {
        retError = 1;
        printf("%s fft %d  bin %d : inverse FFT doesn't match original signal! errSum = %g ; mean err = %g\n", (cplx ? "cplx":"real"), N, k, errSum, errSum / N);
      }

      break;
    }

  }
  PF(destroy_setup)(s);
  PF(aligned_free)(X);
  PF(aligned_free)(Y);
  PF(aligned_free)(Z);
  PF(aligned_free)(I);
  PF(aligned_free)(R);
  PF(aligned_free)(W);

  return retError;
}

/* check that pffft_zconvolve() matches pffft_zconvolve_scale(.., 1.0)
   bit-exactly, and that circular convolution with a delayed impulse
   delays the signal (the backward transform carries the usual factor N) */
static int test_zconvolve_unscaled(int N)
{
  int j, retError = 0;
  setup_t *s;
  pffft_scalar *X, *H, *SX, *SH, *CNew, *CRef, *Y, *W;

  s = TEST_NEW_SETUP(N, PFFFT_REAL);
  assert(s);
  X    = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  H    = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  SX   = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  SH   = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  CNew = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  CRef = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  Y    = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  W    = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));

  for ( j = 0; j < N; ++j ) {
    X[j] = (pffft_scalar)(sin(0.1*j) + 0.3*cos(0.9*j));
    H[j] = (j == 4 ? (pffft_scalar)1.0 : (pffft_scalar)0.0); /* impulse delayed by 4 samples */
  }

  PF(transform)(s, X, SX, W, PFFFT_FORWARD);
  PF(transform)(s, H, SH, W, PFFFT_FORWARD);

  PF(zconvolve)(s, SX, SH, CNew);
  PF(zconvolve_scale)(s, SX, SH, CRef, 1.0);

  if ( memcmp(CNew, CRef, N * sizeof(pffft_scalar)) != 0 ) {
    printf("real fft %d: zconvolve() differs from zconvolve_scale(.., 1.0)\n", N);
    retError = 1;
  }

  /* the header promises "dft_a, dft_b and dft_ab pointers may alias":
     both in-place forms must match the out-of-place result bit-exactly.
     The kernels latch the DC/Nyquist lanes before the vector loop and
     write them back after it, which only works if the compiler is not
     told (via restrict) that the destination cannot alias the inputs. */
  memcpy(CNew, SX, N * sizeof(pffft_scalar));
  PF(zconvolve)(s, CNew, SH, CNew);
  if ( memcmp(CNew, CRef, N * sizeof(pffft_scalar)) != 0 ) {
    printf("real fft %d: in-place zconvolve(a, b, a) differs from out-of-place\n", N);
    retError = 1;
  }
  memcpy(CNew, SH, N * sizeof(pffft_scalar));
  PF(zconvolve)(s, SX, CNew, CNew);
  if ( memcmp(CNew, CRef, N * sizeof(pffft_scalar)) != 0 ) {
    printf("real fft %d: in-place zconvolve(a, b, b) differs from out-of-place\n", N);
    retError = 1;
  }
  memcpy(CNew, SX, N * sizeof(pffft_scalar));
  PF(zconvolve_scale)(s, CNew, SH, CNew, 1.0);
  if ( memcmp(CNew, CRef, N * sizeof(pffft_scalar)) != 0 ) {
    printf("real fft %d: in-place zconvolve_scale(a, b, a) differs from out-of-place\n", N);
    retError = 1;
  }
  memcpy(CNew, SH, N * sizeof(pffft_scalar));
  PF(zconvolve_scale)(s, SX, CNew, CNew, 1.0);
  if ( memcmp(CNew, CRef, N * sizeof(pffft_scalar)) != 0 ) {
    printf("real fft %d: in-place zconvolve_scale(a, b, b) differs from out-of-place\n", N);
    retError = 1;
  }
  PF(zconvolve)(s, SX, SH, CNew);   /* recompute out-of-place for the round trip below */

  PF(transform)(s, CNew, Y, W, PFFFT_BACKWARD);
  for ( j = 0; j < N-4; ++j ) {
    pffft_scalar expected = (pffft_scalar)(X[j]);
    pffft_scalar got      = (pffft_scalar)(Y[j+4] / N);
    if ( !(fabs(got - expected) <= 1e-4) ) {
      printf("real fft %d: delayed convolution mismatch at j = %d : got %g, expected %g\n",
             N, j, (double)got, (double)expected);
      retError = 1;
      break;
    }
  }

  PF(aligned_free)(X); PF(aligned_free)(H); PF(aligned_free)(SX); PF(aligned_free)(SH);
  PF(aligned_free)(CNew); PF(aligned_free)(CRef); PF(aligned_free)(Y); PF(aligned_free)(W);
  PF(destroy_setup)(s);
  return retError;
}

/* The convolutions against results that are known without the library. h is
   an impulse at sample IMPULSE_AT: 1 in a real signal, the imaginary unit i
   in a complex one. So the convolution of a signal with h is the signal,
   shifted by IMPULSE_AT samples, and multiplied by i if it is complex.
   x and c have values without a pattern, so that each coefficient of their
   spectra counts. c is what dft_ab holds before the call. dft_ab can be the
   array of an input: every such case is tested. */
#define IMPULSE_AT 5
static int test_zconvolve_impulse(int N, int cplx)
{
  enum { X, H, C };
  static const char *products[] = { "zconvolve", "zconvolve_scale", "zconvolve_accumulate" };
  /* dft_a and dft_ab; dft_b is always the spectrum of h */
  static const int arrays[][2] = { {X, C}, {X, X}, {X, H}, {H, C}, {H, H} };
  static const char *aliases[] = { "a, b, c", "a, b, a", "a, b, b", "a, a, c", "a, a, a" };
  const double limit = 32 * EPSILON; /* the signals are at most 1 */
  const pffft_scalar scaling = (pffft_scalar)0.375;
  const int step = cplx ? 2 : 1, nf = step * N;
  const size_t bytes = (size_t)nf * sizeof(pffft_scalar);
  pffft_scalar *signal[3], *spectrum[3], *S[3], *y, *w;
  unsigned seed = 1;
  int i, j, k, product, retError = 0;
  setup_t *s = TEST_NEW_SETUP(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL);
  assert(s);

  y = (pffft_scalar*)PF(aligned_malloc)(bytes);
  w = (pffft_scalar*)PF(aligned_malloc)(bytes);
  for ( k = 0; k < 3; ++k ) {
    signal[k]   = (pffft_scalar*)PF(aligned_malloc)(bytes);
    spectrum[k] = (pffft_scalar*)PF(aligned_malloc)(bytes);
    S[k]        = (pffft_scalar*)PF(aligned_malloc)(bytes);
    for ( j = 0; j < nf; ++j ) {
      seed = seed * 1103515245u + 12345u;
      signal[k][j] = (pffft_scalar)((int)((seed >> 16) & 0x7fff) - 0x4000) / 0x4000;
    }
    if ( k == H ) {
      memset(signal[H], 0, bytes);
      signal[H][step * IMPULSE_AT + step - 1] = 1;
    }
    PF(transform)(s, signal[k], spectrum[k], w, PFFFT_FORWARD);
  }

  for ( product = 0; product < 3; ++product )
  for ( i = 0; i < (int)(sizeof(arrays)/sizeof(arrays[0])); ++i ) {
    const int a = arrays[i][0], ab = arrays[i][1];
    const double factor = product == 0 ? 1.0 : (double)scaling;
    for ( k = 0; k < 3; ++k )
      memcpy(S[k], spectrum[k], bytes);
    if ( product == 0 )      PF(zconvolve)(s, S[a], S[H], S[ab]);
    else if ( product == 1 ) PF(zconvolve_scale)(s, S[a], S[H], S[ab], scaling);
    else                     PF(zconvolve_accumulate)(s, S[a], S[H], S[ab], scaling);
    PF(transform)(s, S[ab], y, w, PFFFT_BACKWARD);
    for ( j = 0; j < nf; ++j ) {
      const pffft_scalar *from = signal[a] + step * ((j / step - IMPULSE_AT + N) % N);
      /* i * (re + i*im) = -im + i*re */
      const double shifted = !cplx ? from[0] : j % 2 ? from[0] : -from[1];
      const double want = factor * shifted + (product == 2 ? signal[ab][j] : 0.0);
      const double got = (double)y[j] / N;
      if ( !(fabs(got - want) <= limit) ) {
        printf("%s(%s) %s fft %d: element %d : got %g, expected %g\n",
               products[product], aliases[i], (cplx ? "cplx" : "real"), N, j, got, want);
        retError = 1;
        break;
      }
    }
  }

  for ( k = 0; k < 3; ++k ) {
    PF(aligned_free)(signal[k]); PF(aligned_free)(spectrum[k]); PF(aligned_free)(S[k]);
  }
  PF(aligned_free)(y); PF(aligned_free)(w);
  PF(destroy_setup)(s);
  return retError;
}

/* pffft_zconvolve_accumulate() must add to dft_ab what
   pffft_zconvolve_scale() writes for the same spectra, also where dft_ab is
   one of them. The two functions share their loop, so this does not check
   the products: test_zconvolve_impulse() does. dft_ab starts with distinct
   values other than zero, so that an element that is left out shows. The
   sum can be fused with the product, so the comparison allows a few
   roundings of the largest values. */
static int test_zconvolve_accumulate(int N, int cplx)
{
  int j, retError = 0;
  const int nf = ( cplx ? 2 : 1 ) * N;
  double largest = 0, limit;
  const pffft_scalar scaling = (pffft_scalar)0.375;
  setup_t *s;
  pffft_scalar *X, *H, *A, *B, *C, *C0, *D, *W;

  s = TEST_NEW_SETUP(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL);
  assert(s);
  X  = (pffft_scalar*)PF(aligned_malloc)(nf * sizeof(pffft_scalar));
  H  = (pffft_scalar*)PF(aligned_malloc)(nf * sizeof(pffft_scalar));
  A  = (pffft_scalar*)PF(aligned_malloc)(nf * sizeof(pffft_scalar));
  B  = (pffft_scalar*)PF(aligned_malloc)(nf * sizeof(pffft_scalar));
  C  = (pffft_scalar*)PF(aligned_malloc)(nf * sizeof(pffft_scalar));
  C0 = (pffft_scalar*)PF(aligned_malloc)(nf * sizeof(pffft_scalar));
  D  = (pffft_scalar*)PF(aligned_malloc)(nf * sizeof(pffft_scalar));
  W  = (pffft_scalar*)PF(aligned_malloc)(nf * sizeof(pffft_scalar));

  for ( j = 0; j < nf; ++j ) {
    X[j] = (pffft_scalar)(sin(0.37*j) + 0.5*cos(1.71*j + 0.3));
    H[j] = (pffft_scalar)(cos(0.11*j) - 0.25*sin(0.53*j));
  }
  PF(transform)(s, X, A, W, PFFFT_FORWARD);
  PF(transform)(s, H, B, W, PFFFT_FORWARD);

  for ( j = 0; j < nf; ++j )
    C0[j] = C[j] = (pffft_scalar)(1000.0 + j);

  PF(zconvolve_accumulate)(s, A, B, C, scaling);
  PF(zconvolve_scale)(s, A, B, D, scaling);

  for ( j = 0; j < nf; ++j ) {
    largest = fmax(largest, fabs((double)A[j]));
    largest = fmax(largest, fabs((double)B[j]));
    largest = fmax(largest, fabs((double)C0[j]));
    largest = fmax(largest, fabs((double)D[j]));
  }
  limit = 4 * EPSILON * largest;

  for ( j = 0; j < nf; ++j ) {
    const double got  = (double)C[j];
    const double want = (double)C0[j] + (double)D[j];
    if ( !(fabs(got - want) <= limit) ) {
      printf("zconvolve_accumulate %s fft %d: element %d : got %g, expected %g\n",
             (cplx ? "cplx" : "real"), N, j, got, want);
      retError = 1;
      break;
    }
  }

  /* documented aliasing: dft_ab == dft_a (accumulate the product into
     the first operand) and dft_ab == dft_b must both work */
  memcpy(C, A, nf * sizeof(pffft_scalar));
  PF(zconvolve_accumulate)(s, C, B, C, scaling);
  for ( j = 0; j < nf; ++j ) {
    const double got  = (double)C[j];
    const double want = (double)A[j] + (double)D[j];
    if ( !(fabs(got - want) <= limit) ) {
      printf("in-place zconvolve_accumulate(a, b, a) %s fft %d: element %d : got %g, expected %g\n",
             (cplx ? "cplx" : "real"), N, j, got, want);
      retError = 1;
      break;
    }
  }
  memcpy(C, B, nf * sizeof(pffft_scalar));
  PF(zconvolve_accumulate)(s, A, C, C, scaling);
  for ( j = 0; j < nf; ++j ) {
    const double got  = (double)C[j];
    const double want = (double)B[j] + (double)D[j];
    if ( !(fabs(got - want) <= limit) ) {
      printf("in-place zconvolve_accumulate(a, b, b) %s fft %d: element %d : got %g, expected %g\n",
             (cplx ? "cplx" : "real"), N, j, got, want);
      retError = 1;
      break;
    }
  }

  PF(aligned_free)(X); PF(aligned_free)(H); PF(aligned_free)(A); PF(aligned_free)(B);
  PF(aligned_free)(C); PF(aligned_free)(C0); PF(aligned_free)(D); PF(aligned_free)(W);
  PF(destroy_setup)(s);
  return retError;
}

/* pffft_zconvolve_no_accu(), the deprecated name of pffft_zconvolve_scale():
   the same bits. It overwrites dft_ab, which starts with other values. */
#if defined(__GNUC__) || defined(__clang__)
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#elif defined(_MSC_VER)
#  pragma warning(push)
#  pragma warning(disable : 4996)
#endif
static int test_zconvolve_no_accu(int N, int cplx)
{
  const int nf = ( cplx ? 2 : 1 ) * N;
  const size_t bytes = (size_t)nf * sizeof(pffft_scalar);
  int j, retError = 0;
  setup_t *s = TEST_NEW_SETUP(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL);
  pffft_scalar *A  = (pffft_scalar*)PF(aligned_malloc)(bytes);
  pffft_scalar *B  = (pffft_scalar*)PF(aligned_malloc)(bytes);
  pffft_scalar *C  = (pffft_scalar*)PF(aligned_malloc)(bytes);
  pffft_scalar *D  = (pffft_scalar*)PF(aligned_malloc)(bytes);
  assert(s);
  for ( j = 0; j < nf; ++j ) {
    A[j] = (pffft_scalar)(j + 1);
    B[j] = (pffft_scalar)(nf - 2 * j);
    C[j] = (pffft_scalar)1000;
    D[j] = (pffft_scalar)-1000;
  }
  PF(zconvolve_no_accu)(s, A, B, C, (pffft_scalar)0.25);
  PF(zconvolve_scale)(s, A, B, D, (pffft_scalar)0.25);
  if ( memcmp(C, D, bytes) != 0 ) {
    printf("%s fft %d: zconvolve_no_accu() differs from zconvolve_scale()\n", (cplx ? "cplx" : "real"), N);
    retError = 1;
  }
  PF(aligned_free)(A); PF(aligned_free)(B); PF(aligned_free)(C); PF(aligned_free)(D);
  PF(destroy_setup)(s);
  return retError;
}
#if defined(__GNUC__) || defined(__clang__)
#  pragma GCC diagnostic pop
#elif defined(_MSC_VER)
#  pragma warning(pop)
#endif

/* pffft_cpu_describe(): returns the length of the whole text, whatever the
   buffer takes, terminates what it writes, and writes nothing behind the
   buffer. Returns 1 on failure. */
static int test_cpu_describe(void)
{
  char text[512], buf[512];
  const int len = PF(cpu_describe)(text, (int)sizeof text);
  const int sizes[] = { 0, 1, len, len + 1 }; /* len: the last character does not fit */
  int i, ret = 0;
  if ( len < 1 || len > (int)sizeof text - 2 || strlen(text) != (size_t)len ) {
    printf("cpu_describe: returned %d for a text of another length\n", len);
    return 1;
  }
  for ( i = 0; i < (int)(sizeof(sizes)/sizeof(sizes[0])); ++i ) {
    const int size = sizes[i];
    int got;
    memset(buf, '#', sizeof buf);
    got = PF(cpu_describe)(buf, size);
    if ( got != len ) {
      printf("cpu_describe: returned %d for a buffer of %d bytes, expected %d\n", got, size, len);
      ret = 1;
    }
    if ( buf[size] != '#' ) {
      printf("cpu_describe: wrote behind a buffer of %d bytes\n", size);
      ret = 1;
    }
    if ( size > 0 && (memcmp(buf, text, (size_t)size - 1) != 0 || buf[size - 1] != 0) ) {
      printf("cpu_describe: wrong text in a buffer of %d bytes\n", size);
      ret = 1;
    }
  }
  return ret;
}

/* zero-phase filtering check: a linear-phase FIR centered at t = 0
   with left-hand taps wrapped around the block must produce exactly the
   circular convolution of the wrapped filter with the signal when its
   unordered spectrum is converted via pffft_zconvert_zp() and applied
   with pffft_zconvolve_zp(). Also cross-checks against the plain
   complex multiply and verifies the REAL-only guard. */
static int test_zerophase(int N)
{
  int j, k, retError = 0;
  setup_t *s;
  setup_t *scplx;
  /* symmetric FIR, centered at t = 0 : taps h[-4 .. 4] */
  pffft_scalar ht[9] = { 0.03, -0.10, 0.25, 0.75, 1.0, 0.75, 0.25, -0.10, 0.03 };
  pffft_scalar *X, *W, *H, *HZP, *HZPN, *C, *CRef, *Y;
  s = TEST_NEW_SETUP(N, PFFFT_REAL);
  scplx = TEST_NEW_SETUP(N, PFFFT_COMPLEX);
  assert(s && scplx);
  X    = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  W    = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  H    = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  HZP  = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  HZPN = (pffft_scalar*)PF(aligned_malloc)(N * sizeof(pffft_scalar));
  C    = (pffft_scalar*)PF(aligned_malloc)(2 * N * sizeof(pffft_scalar));
  CRef = (pffft_scalar*)PF(aligned_malloc)(2 * N * sizeof(pffft_scalar));
  Y    = (pffft_scalar*)PF(aligned_malloc)(2 * N * sizeof(pffft_scalar));

  if ( PF(zconvert_zp)(scplx, W, HZP, 1.0) == 0 ) {
    printf("zero-phase fft %d: zconvert_zp accepted a PFFFT_COMPLEX setup!\n", N);
    retError = 1;
  }
  if ( PF(zconvolve_zp)(scplx, C, HZP, CRef) == 0 ) {
    printf("zero-phase fft %d: zconvolve_zp accepted a PFFFT_COMPLEX setup!\n", N);
    retError = 1;
  }

  for ( j = 0; j < N; ++j ) {
    X[j] = (pffft_scalar)(sin(0.37*j) + 0.5*cos(1.71*j + 0.3));
    W[j] = (pffft_scalar)0.0;
  }
  for ( j = 0; j <= 4; ++j )      W[j] = (pffft_scalar)ht[4+j];   /* h[0..4] */
  for ( j = 1; j <= 4; ++j )      W[N-j] = (pffft_scalar)ht[4-j]; /* h[-4..-1] wrapped */

  PF(transform)(s, X, C, NULL, PFFFT_FORWARD);
  PF(transform)(s, W, H, NULL, PFFFT_FORWARD);

  if ( PF(zconvert_zp)(s, H, HZP, 1.0) != 0 ) {
    printf("zero-phase fft %d: zconvert_zp failed on a PFFFT_REAL setup!\n", N);
    retError = 1;
  }

  /* zero-phase invariants, layout-independent by construction:
     1) conversion writes EVERY lane of its destination -- sentinel-fill
        first so unwritten lanes cannot hide; no lane-value assumptions
        needed.
     2) conversion is linear in scaling.
     Lane-level value correctness is covered by the cross-check and the
     time-domain round-trip below, which compare whole buffers without
     lane-position assumptions. */
  for ( j = 0; j < N; ++j )
    CRef[j] = (pffft_scalar)123456789.0;
  if ( PF(zconvert_zp)(s, H, CRef, 2.0) != 0 ) {
    printf("zero-phase fft %d: zconvert_zp(scaling=2) failed!\n", N);
    retError = 1;
  }
  for ( j = 0; j < N; ++j ) {
    if ( CRef[j] == (pffft_scalar)123456789.0 ) {
      printf("zero-phase fft %d: zconvert_zp left float %d unwritten\n", N, j);
      retError = 1;
      break;
    }
  }
  /* linearity: convert(scaling=1) then double must equal convert(2.0) */
  {
    int lin_bad = -1;
    for ( j = 0; j < N; ++j ) {
      if ( !(fabs((double)(HZP[j]*2 - CRef[j])) <= 1e-3 * (fabs((double)HZP[j]) + 1.0)) ) {
        lin_bad = j;
        break;
      }
    }
    if ( lin_bad >= 0 ) {
      printf("zero-phase fft %d: zconvert_zp not linear in scaling at float %d : 2*%g != %g\n",
             N, lin_bad, (double)HZP[lin_bad], (double)CRef[lin_bad]);
      retError = 1;
    }
  }

  /* documented aliasing: in == out must work (zeroing the lanes before
     they are saved would destroy the Nyquist lane before it is read) */
  {
    for ( j = 0; j < N; ++j )
      CRef[j] = H[j];
    if ( PF(zconvert_zp)(s, CRef, CRef, 1.0) != 0 ) {
      printf("zero-phase fft %d: in-place zconvert_zp failed\n", N);
      retError = 1;
    }
    for ( j = 0; j < N; ++j ) {
      /* identical operations in identical order: any difference is a
         real defect, so exact comparison */
      if ( CRef[j] != HZP[j] ) {
        printf("zero-phase fft %d: in-place zconvert_zp differs from out-of-place at float %d : %g vs %g\n",
               N, j, (double)CRef[j], (double)HZP[j]);
        retError = 1;
        break;
      }
    }
  }
  /* unit-gain round trip: with scaling == 1, the 1/N applied by
     zconvert_zp() completes the backward transform's factor N, so Y
     must match the direct time-domain circular convolution without
     any rescaling */
  {
    for ( j = 0; j < N; ++j )
      CRef[j] = C[j];
    PF(zconvolve_zp)(s, CRef, HZP, CRef);        /* in-place is documented legal */
    PF(transform)(s, CRef, Y, NULL, PFFFT_BACKWARD);
    for ( j = 0; j < N; ++j ) {
      pffft_scalar ref = 0;
      for ( k = -4; k <= 4; ++k )
        ref += (pffft_scalar)(ht[4+k] * X[(j-k+N) % N]);
      if ( !(fabs((double)(Y[j]) - (double)(ref)) <= 1e-4 * (fabs((double)ref) + 1.0)) ) {
        printf("zero-phase fft %d: sample %d : got %g expected %g\n", N, j, (double)(Y[j]), (double)ref);
        retError = 1;
        break;
      }
    }
  }

  /* bit-exact cross-check against the plain complex multiply:
     converting with scaling == N cancels the internal 1/N, restoring
     the raw zero-phase spectrum */
  if ( PF(zconvert_zp)(s, H, HZPN, (pffft_scalar)N) != 0 ) {
    printf("zero-phase fft %d: zconvert_zp(scaling=N) failed!\n", N);
    retError = 1;
  }
  PF(zconvolve_scale)(s, C, HZPN, CRef, 1.0);      /* reference from pristine C */
  PF(zconvolve_zp)(s, C, HZPN, C);             /* in-place is documented legal */
  /* unordered layout is not interleaved re/im pairs: compare flat.
     with a correctly converted zero-phase filter (H_im == 0) the plain
     complex multiply collapses to exactly what the zp path computes, and
     zconvolve_scale's REAL epilogue writes the DC and Nyquist lanes with
     the same component-wise products -- so every float must match. */
  for ( j = 0; j < N; ++j ) {
    if ( !(fabs((double)(C[j] - CRef[j])) <= 1e-3) ) {
      printf("zero-phase fft %d: zp convolve differs from plain convolve at float %d\n", N, j);
      retError = 1;
      break;
    }
  }

  PF(aligned_free)(X); PF(aligned_free)(W); PF(aligned_free)(H); PF(aligned_free)(HZP); PF(aligned_free)(HZPN); PF(aligned_free)(C); PF(aligned_free)(CRef); PF(aligned_free)(Y);
  PF(destroy_setup)(s);
  PF(destroy_setup)(scplx);
  return retError;
}


/* small functions inside pffft_f32.cpp that will detect (compiler) bugs with respect to simd instructions */
void validate_pffft_simd();
int  validate_pffft_simd_ex(FILE * DbgOut);
void validate_pffftd_simd();
int  validate_pffftd_simd_ex(FILE * DbgOut); /* the number of errors; -1 with one lane: no test */
/* validate_*_simd_ex() of the k-th SIMD variant: -1 if the build lacks it,
   -2 if this CPU cannot run it (selftest_simd.hpp) */
int  validate_pffft_simd_variant_ex(int k, FILE * DbgOut);
int  validate_pffftd_simd_variant_ex(int k, FILE * DbgOut);



/* pffft_new_setup_tuned(): what it does with the size field. Returns 1 on
   failure. */
static int test_tuning(void)
{
  pffft_tuning_t t;
  int ret = 0;
  setup_t *s;
  int k, nvariants;
  memset(&t, 0, sizeof t);
  PF(default_tuning)(&t, sizeof t);
  if (t.size != sizeof t) { printf("default_tuning: size %d, not %d\n", (int)t.size, (int)sizeof t); ret = 1; }
  {
    /* a caller with a larger struct (a newer header): the library fills
       its own fields and says how far it got */
    struct { pffft_tuning_t t; size_t more; } big;
    big.more = 12345;
    PF(default_tuning)(&big.t, sizeof big);
    if (big.t.size != sizeof big.t || big.more != 12345) { printf("default_tuning wrote past its fields\n"); ret = 1; }
    /* a caller with a smaller one (an older header): only its fields */
    memset(&big, 0xAB, sizeof big);
    PF(default_tuning)(&big.t, sizeof big.t.size + sizeof big.t.split_max_real);
    if (big.t.size != sizeof big.t.size + sizeof big.t.split_max_real || big.t.split_max_real == (size_t)0xABABABABABABABABull ||
        big.t.split_max_complex != (size_t)0xABABABABABABABABull) { printf("default_tuning ignored the size\n"); ret = 1; }
  }
  /* NULL: the default */
  s = PF(new_setup_tuned)(64, PFFFT_REAL, NULL);
  if (!s) { printf("new_setup_tuned(NULL) failed\n"); ret = 1; }
  PF(destroy_setup)(s);
  /* a size of 0 is a tuning that was not set */
  t.size = 0;
  s = PF(new_setup_tuned)(64, PFFFT_REAL, &t);
  if (s) { printf("new_setup_tuned with size 0 did not fail\n"); ret = 1; }
  PF(destroy_setup)(s);
  /* a caller that knows only the first field */
  t.size = sizeof t.size + sizeof t.split_max_real;
  s = PF(new_setup_tuned)(64, PFFFT_COMPLEX, &t);
  if (!s) { printf("new_setup_tuned with an old size failed\n"); ret = 1; }
  PF(destroy_setup)(s);
  /* the SIMD variants: the default is 0, the best this CPU runs; one past
     the last, and a negative one, give NULL */
  PF(default_tuning)(&t, sizeof t);
  for (nvariants = 0; PF(variant_name)(nvariants + 1); nvariants++) {}
  if (nvariants < 1 || PF(variant_name)(0) || PF(variant_name)(-1)) { printf("variant_name: %d variants, or a name for k < 1\n", nvariants); ret = 1; }
  if (t.variant != 0) {
    printf("default_tuning: variant %d, not 0 (the best this CPU runs)\n", t.variant);
    ret = 1;
  }
  s = PF(new_setup_tuned)(64, PFFFT_REAL, NULL);
  if (!s || strcmp(PF(variant_in_use)(s), PF(default_variant)()) != 0) { printf("new_setup does not run default_variant()\n"); ret = 1; }
  PF(destroy_setup)(s);
  if (PF(variant_in_use)(NULL)) { printf("variant_in_use(NULL) is not NULL\n"); ret = 1; }
  for (k = 1; k <= nvariants; k++) { /* a variant this CPU cannot run gives NULL too */
    t.variant = k;
    s = PF(new_setup_tuned)(64, PFFFT_REAL, &t);
    if (s && strcmp(PF(variant_in_use)(s), PF(variant_name)(k)) != 0) { printf("variant=%d runs %s, not %s\n", k, PF(variant_in_use)(s), PF(variant_name)(k)); ret = 1; }
    if (k == 1 && !s) { printf("variant=1, the baseline, gave no setup\n"); ret = 1; }
    PF(destroy_setup)(s);
  }
  /* variant = 0: the best variant this CPU runs, the one new_setup() takes;
     also from a struct that is all zero but its size */
  t.variant = 0;
  s = PF(new_setup_tuned)(64, PFFFT_REAL, &t);
  if (!s || strcmp(PF(variant_in_use)(s), PF(default_variant)()) != 0) { printf("variant=0 does not run default_variant()\n"); ret = 1; }
  PF(destroy_setup)(s);
  {
    pffft_tuning_t z;
    memset(&z, 0, sizeof z);
    z.size = sizeof z;
    s = PF(new_setup_tuned)(64, PFFFT_REAL, &z);
    if (!s || strcmp(PF(variant_in_use)(s), PF(default_variant)()) != 0) { printf("a zeroed tuning does not run default_variant()\n"); ret = 1; }
    PF(destroy_setup)(s);
  }
  PF(default_tuning)(&t, sizeof t);
  t.variant = nvariants + 1;
  s = PF(new_setup_tuned)(64, PFFFT_REAL, &t);
  if (s) { printf("variant=%d, past the last variant, did not fail\n", nvariants + 1); ret = 1; }
  PF(destroy_setup)(s);
  t.variant = -1;
  s = PF(new_setup_tuned)(64, PFFFT_REAL, &t);
  if (s) { printf("variant=-1 did not fail\n"); ret = 1; }
  PF(destroy_setup)(s);
  if (!ret) printf("tests for pffft_new_setup_tuned() succeeded successfully.\n");
  return ret;
}

/* Whether the library splits long transforms. If not, the thresholds split_*
   have no effect. */
#ifdef PFFFT_DISABLE_LONG_TRANSFORMS
#define SPLIT_TRANSFORMS 0
#else
#define SPLIT_TRANSFORMS 1
#endif

/* Whether complex transforms with eight lanes can be split: only in single
   precision on x86-64. Without eight lanes, the value does not matter. */
#if defined(__riscv) || !SPLIT_TRANSFORMS
#define EIGHT_LANES_SPLIT 0
#else
#define EIGHT_LANES_SPLIT (sizeof(pffft_scalar) == 4)
#endif

/* Whether every build with eight lanes also has radix 8 at the beginning of
   split transforms: only on x86-64. */
#if defined(__riscv) || !SPLIT_TRANSFORMS
#define SPLIT_RADIX8 0
#else
#define SPLIT_RADIX8 1
#endif

/* Setups with and without eight lanes (eight_lanes_max_complex;
   x86-64 builds for AVX2 and FMA, or AVX-512F and FMA for double; float in
   64-bit RISC-V builds for vector registers of 256 bits; float also real
   transforms): the same ordered transform up to rounding, both directions, for
   complex lengths that are multiples of 64 (with the factors 3 and 5 of the
   radix-6 plan) and real lengths that are multiples of 128. The setup
   with eight lanes is consistent with itself: transform + zreorder gives the
   bits of the ordered transform, the unordered round trip gives x times N, and
   the three convolutions agree with those of four lanes. Elsewhere both setups
   run four lanes and agree exactly.
   The order of the unordered output tells the two apart. With
   --eight-lanes, a setup must run eight lanes up to eight_lanes_max_complex,
   even if split_max_complex is smaller. In every build, a setup must run four
   lanes above eight_lanes_max_complex. If eight_lanes_max_complex is SIZE_MAX,
   real transforms must have four lanes above split_max_real. Complex ones must
   have them above split_max_complex, but only in double precision and on
   RISC-V, where eight lanes cannot be split. In a build that splits no
   transforms, the split limits must not change the number of lanes.
   Returns 1 on failure. */
static int test_eight_lanes(void)
{
  static const int sizes[] = {64, 128, 192, 320, 960, 1536, 1920, 4096, 15360, 65536};
  const double tol = sizeof(pffft_scalar) == 4 ? 1e-5 : 1e-13;
  const int count = (int)(sizeof sizes / sizeof sizes[0]);
  int i, four_lanes, k, d, ret = 0;
  const int expect_real = g_expect_eight_lanes && sizeof(pffft_scalar) == 4;
  for (i = 0; i < 2 * count; ++i) {
    const int real = i >= count; /* a real transform with an array of the same size */
    const pffft_transform_t transform = real ? PFFFT_REAL : PFFFT_COMPLEX;
    const char *kind = real ? "real" : "complex";
    const int len = 2 * sizes[i % count], N = real ? len : len / 2;
    const size_t bytes = (size_t)len * sizeof(pffft_scalar); /* of the array */
    pffft_tuning_t eight, four;
    setup_t *s8, *s4;
    pffft_scalar *x, *y8, *y4, *u, *w;
    PF(default_tuning)(&eight, sizeof eight);
    if (g_tuning) eight.variant = g_tuning->variant;
    eight.eight_lanes_max_complex = bytes;
    eight.split_max_real = bytes;
    eight.split_max_complex = i % 2 ? bytes : bytes - 1; /* does not change the bits of eight lanes */
    eight.split_radix8_min_complex = (size_t)-1; /* radix 8 would change them */
    /* a real transform without any limit: split_max_complex is not its limit */
    if (real && i % 2 == 0) eight.eight_lanes_max_complex = eight.split_max_real = (size_t)-1;
    four = eight;
    four.eight_lanes_max_complex = 0;
    s8 = PF(new_setup_tuned)(N, transform, &eight);
    s4 = PF(new_setup_tuned)(N, transform, &four);
    x = PF(aligned_malloc)((size_t)len * sizeof *x);
    y8 = PF(aligned_malloc)((size_t)len * sizeof *x);
    y4 = PF(aligned_malloc)((size_t)len * sizeof *x);
    u = PF(aligned_malloc)((size_t)len * sizeof *x);
    w = PF(aligned_malloc)((size_t)len * sizeof *x);
    if (!s8 || !s4 || !x || !y8 || !y4 || !u || !w) { printf("eight lanes: no setup for %d\n", N); ret = 1; }
    else {
      for (k = 0; k < len; ++k) x[k] = (pffft_scalar)(k * 7919 % 2003 - 1001) / 1001;
      for (d = 0; d < 2; ++d) {
        pffft_direction_t dir = d ? PFFFT_BACKWARD : PFFFT_FORWARD;
        double err = 0, ref = 0;
        PF(transform_ordered)(s8, x, y8, w, dir);
        PF(transform_ordered)(s4, x, y4, w, dir);
        for (k = 0; k < len; ++k) {
          err += ((double)y8[k] - y4[k]) * ((double)y8[k] - y4[k]);
          ref += (double)y4[k] * y4[k];
        }
        if (!(err <= tol * tol * ref)) {
          printf("%s %d %s: eight lanes differ from four by %g (relative)\n", kind, N, d ? "backward" : "forward", sqrt(err / ref));
          ret = 1;
        }
        /* transform + zreorder: the bits of the ordered transform */
        if (d == 0) {
          PF(transform)(s8, x, u, w, PFFFT_FORWARD);
          PF(zreorder)(s8, u, y4, PFFFT_FORWARD);
        } else {
          PF(zreorder)(s8, x, u, PFFFT_BACKWARD);
          PF(transform)(s8, u, y4, w, PFFFT_BACKWARD);
        }
        if (memcmp(y8, y4, (size_t)len * sizeof *x)) {
          printf("%s %d %s: transform + zreorder differ from the ordered transform\n", kind, N, d ? "backward" : "forward");
          ret = 1;
        }
      }
      /* the unordered round trip */
      {
        double err = 0, ref = 0;
        PF(transform)(s8, x, u, w, PFFFT_FORWARD);
        PF(transform)(s8, u, y8, w, PFFFT_BACKWARD);
        for (k = 0; k < len; ++k) {
          double e = (double)y8[k] / N - x[k];
          err += e * e;
          ref += (double)x[k] * x[k];
        }
        if (!(err <= tol * tol * ref)) { printf("%s %d: the unordered round trip is off by %g\n", kind, N, sqrt(err / ref)); ret = 1; }
      }
      /* the unordered output: another order with eight lanes */
      PF(transform)(s8, x, y8, w, PFFFT_FORWARD);
      PF(transform)(s4, x, y4, w, PFFFT_FORWARD);
      if ((real ? expect_real : g_expect_eight_lanes) && !memcmp(y8, y4, bytes)) {
        printf("%s %d: the setup does not run eight lanes\n", kind, N);
        ret = 1;
      }
      /* four lanes for arrays one byte too large for eight_lanes_max_complex.
         If this is SIZE_MAX, arrays one byte too large for the split limit have
         four lanes too, but not in a build that splits no transforms */
      for (d = 0; d < (real || !EIGHT_LANES_SPLIT ? 2 : 1); ++d) {
        const int keeps_lanes = d && !SPLIT_TRANSFORMS;
        setup_t *split8, *split4;
        eight.eight_lanes_max_complex = d ? (size_t)-1 : bytes - 1;
        eight.split_max_complex = four.split_max_complex = d ? bytes - 1 : bytes;
        eight.split_max_real = four.split_max_real = eight.split_max_complex;
        split8 = PF(new_setup_tuned)(N, transform, &eight);
        split4 = PF(new_setup_tuned)(N, transform, &four);
        if (split8) PF(transform)(split8, x, y8, w, PFFFT_FORWARD);
        if (split4) PF(transform)(keeps_lanes ? s8 : split4, x, y4, w, PFFFT_FORWARD);
        if (!split8 || !split4 || memcmp(y8, y4, bytes)) {
          if (keeps_lanes) printf("%s %d: the split limit changes the number of lanes\n", kind, N);
          else printf("%s %d: the setup runs eight lanes above %s\n", kind, N, d ? "the split limit" : "eight_lanes_max_complex");
          ret = 1;
        }
        PF(destroy_setup)(split8);
        PF(destroy_setup)(split4);
      }
      /* x convolved with itself: zconvolve_scale, zconvolve and
         zconvolve_accumulate */
      for (d = 0; d < 3; ++d) {
        double err = 0, ref = 0;
        for (four_lanes = 0; four_lanes < 2; ++four_lanes) {
          setup_t *s = four_lanes ? s4 : s8;
          PF(transform)(s, x, u, w, PFFFT_FORWARD);
          /* not 0: zconvolve_accumulate adds to it, the others overwrite it */
          memcpy(w, u, (size_t)len * sizeof *x);
          if (d == 0) PF(zconvolve_scale)(s, u, u, w, (pffft_scalar)0.5);
          else if (d == 1) PF(zconvolve)(s, u, u, w);
          else PF(zconvolve_accumulate)(s, u, u, w, (pffft_scalar)0.5);
          PF(transform)(s, w, four_lanes ? y4 : y8, u, PFFFT_BACKWARD);
        }
        for (k = 0; k < len; ++k) {
          err += ((double)y8[k] - y4[k]) * ((double)y8[k] - y4[k]);
          ref += (double)y4[k] * y4[k];
        }
        if (!(err <= tol * tol * ref)) {
          printf("%s %d: convolution %d with eight lanes differs from four by %g (relative)\n", kind, N, d, sqrt(err / ref));
          ret = 1;
        }
      }
    }
    PF(aligned_free)(x); PF(aligned_free)(y8); PF(aligned_free)(y4); PF(aligned_free)(u); PF(aligned_free)(w);
    PF(destroy_setup)(s8);
    PF(destroy_setup)(s4);
  }
  if (!ret) printf("setups with and without eight lanes agreed.\n");
  return ret;
}

/* Split complex transforms with eight lanes give the bits of the ones that are
   not split: with one split level and with several, with one sweep for all
   levels and with a sweep per level, both directions, ordered and unordered,
   in place and out of place, and the convolution. The lengths are multiples of
   64, with the factors 3 and 5, and some whose plan ends with the radices 2 and
   6 (384, 1152, 6144). eight_lanes_max_complex is SIZE_MAX or the size of the
   array. SIZE_MAX is left out where eight lanes cannot be split, because long
   transforms have four lanes then. Without eight lanes, all setups run four
   lanes and agree too. Returns 1 on failure. */
static int test_eight_lanes_split(void)
{
  static const int sizes[] = {128, 192, 384, 576, 960, 1152, 1600, 4096, 6144, 15360, 65536};
  const int count = (int)(sizeof sizes / sizeof sizes[0]);
  int i, c, mode, k, ret = 0;
  for (i = 0; i < count; ++i) {
    const int N = sizes[i], len = 2 * N;
    const size_t bytes = (size_t)len * sizeof(pffft_scalar); /* of the array */
    const size_t splits[] = {1, 2048, 16384, bytes - 1};
    pffft_tuning_t t;
    setup_t *whole;
    pffft_scalar *x = PF(aligned_malloc)(bytes), *y = PF(aligned_malloc)(bytes);
    pffft_scalar *z = PF(aligned_malloc)(bytes), *w = PF(aligned_malloc)(bytes);
    PF(default_tuning)(&t, sizeof t);
    if (g_tuning) t.variant = g_tuning->variant;
    t.eight_lanes_max_complex = t.split_max_complex = t.split_radix8_min_complex = (size_t)-1;
    whole = PF(new_setup_tuned)(N, PFFFT_COMPLEX, &t);
    if (!whole || !x || !y || !z || !w) { printf("split eight lanes: no setup for %d\n", N); ret = 1; }
    else {
      for (k = 0; k < len; ++k) x[k] = (pffft_scalar)(k * 7919 % 2003 - 1001) / 1001;
      for (c = 0; c < 16; ++c) {
        setup_t *split;
        t.eight_lanes_max_complex = c & 1 && EIGHT_LANES_SPLIT ? (size_t)-1 : bytes;
        t.split_level_sweeps_min_complex = c & 2 ? (size_t)-1 : 0;
        t.split_max_complex = splits[c / 4];
        split = PF(new_setup_tuned)(N, PFFFT_COMPLEX, &t);
        if (!split) { printf("split eight lanes: no setup for %d\n", N); ret = 1; continue; }
        for (mode = 0; mode < 9; ++mode) {
          const int in_place = mode & 4;
          pffft_direction_t dir = mode & 2 ? PFFFT_BACKWARD : PFFFT_FORWARD;
          if (mode == 8) { /* the convolution of x with itself */
            PF(transform)(whole, x, w, y, PFFFT_FORWARD);
            PF(zconvolve_scale)(whole, w, w, y, (pffft_scalar)0.5);
            PF(transform)(whole, y, y, w, PFFFT_BACKWARD);
            PF(transform)(split, x, w, z, PFFFT_FORWARD);
            PF(zconvolve_scale)(split, w, w, z, (pffft_scalar)0.5);
            PF(transform)(split, z, z, w, PFFFT_BACKWARD);
          } else {
            if (in_place) memcpy(z, x, bytes);
            if (mode & 1) {
              PF(transform_ordered)(whole, x, y, w, dir);
              PF(transform_ordered)(split, in_place ? z : x, z, w, dir);
            } else {
              PF(transform)(whole, x, y, w, dir);
              PF(transform)(split, in_place ? z : x, z, w, dir);
            }
          }
          if (memcmp(y, z, bytes)) {
            printf("complex %d, split setting %d, mode %d: the split changes the bits of eight lanes\n", N, c, mode);
            ret = 1;
          }
        }
        PF(destroy_setup)(split);
      }
    }
    PF(aligned_free)(x); PF(aligned_free)(y); PF(aligned_free)(z); PF(aligned_free)(w);
    PF(destroy_setup)(whole);
  }
  if (!ret) printf("split transforms with eight lanes gave the bits of the ones that are not split.\n");
  return ret;
}

/* Split complex transforms that begin with radix 8 (split_radix8_min_complex;
   x86-64 builds for AVX2 and FMA). They give the results of the transform that
   is not split up to rounding: with one split level and with several, both
   directions, ordered and unordered, in place and out of place, and the
   convolution. One sweep for all levels, a sweep per level, and the kernels
   for large arrays all give the same bits. The lengths have a factor of 512 or
   more, so that eight lanes in single precision and four in double can have
   radix 8, most of them also twice.
   Below split_radix8_min_complex, no transform has radix 8: it has the bits of
   the one that is not split. With --eight-lanes or --split-radix8, the build
   must have radix 8: then the bits must differ from those at some length. In
   builds without radix 8, the threshold has no effect. A build that splits no
   transforms must not have it. Returns 1 on failure. */
static int test_split_radix8(void)
{
  static const int sizes[] = {512, 1024, 1536, 2560, 4096, 7680, 8192, 12288, 20480, 32768, 61440, 65536, 98304};
  const int count = (int)(sizeof sizes / sizeof sizes[0]);
  const double tol = sizeof(pffft_scalar) == 4 ? 1e-6 : 2e-15;
  int i, c, mode, k, other_bits = 0, ret = 0;
  for (i = 0; i < count; ++i) {
    const int N = sizes[i], len = 2 * N;
    const size_t bytes = (size_t)len * sizeof(pffft_scalar); /* of the array */
    const size_t splits[] = {1, 2048, 16384, bytes / 9, bytes / 2, bytes - 1};
    const int nsplits = (int)(sizeof splits / sizeof splits[0]);
    pffft_tuning_t t;
    setup_t *whole;
    pffft_scalar *x = PF(aligned_malloc)(bytes), *y = PF(aligned_malloc)(bytes), *z = PF(aligned_malloc)(bytes);
    pffft_scalar *w = PF(aligned_malloc)(bytes), *first = PF(aligned_malloc)(bytes);
    PF(default_tuning)(&t, sizeof t);
    if (g_tuning) t.variant = g_tuning->variant;
    /* the same number of lanes in all setups */
    t.eight_lanes_max_complex = EIGHT_LANES_SPLIT ? (size_t)-1 : 0;
    t.split_max_complex = (size_t)-1;
    whole = PF(new_setup_tuned)(N, PFFFT_COMPLEX, &t);
    if (!whole || !x || !y || !z || !w || !first) { printf("split radix 8: no setup for %d\n", N); ret = 1; }
    else {
      for (k = 0; k < len; ++k) x[k] = (pffft_scalar)(k * 7919 % 2003 - 1001) / 1001;
      for (mode = 0; mode < 9; ++mode) {
        const int in_place = mode & 4;
        pffft_direction_t dir = mode & 2 ? PFFFT_BACKWARD : PFFFT_FORWARD;
        double ref = 0;
        if (mode == 8) { /* the convolution of x with itself */
          PF(transform)(whole, x, w, y, PFFFT_FORWARD);
          PF(zconvolve_scale)(whole, w, w, y, (pffft_scalar)0.5);
          PF(transform)(whole, y, y, w, PFFFT_BACKWARD);
        }
        else if (mode & 1) PF(transform_ordered)(whole, x, y, w, dir);
        else PF(transform)(whole, x, y, w, dir);
        for (k = 0; k < len; ++k) ref += (double)y[k] * y[k];
        for (c = 0; c < 5 * nsplits; ++c) {
          const int kind = c % 5; /* 4: one byte below the threshold */
          setup_t *split;
          double err = 0;
          t.split_max_complex = splits[c / 5];
          t.split_level_sweeps_min_complex = kind & 1 ? (size_t)-1 : 0;
          t.prefetch_min_complex = t.whole_lines_min_complex = kind & 2 ? 0 : (size_t)-1;
          t.split_radix8_min_complex = kind == 4 ? bytes + 1 : c / 5 % 2 ? bytes : 0;
          split = PF(new_setup_tuned)(N, PFFFT_COMPLEX, &t);
          if (!split) { printf("split radix 8: no setup for %d\n", N); ret = 1; continue; }
          if (mode == 8) {
            PF(transform)(split, x, w, z, PFFFT_FORWARD);
            PF(zconvolve_scale)(split, w, w, z, (pffft_scalar)0.5);
            PF(transform)(split, z, z, w, PFFFT_BACKWARD);
          } else {
            if (in_place) memcpy(z, x, bytes);
            if (mode & 1) PF(transform_ordered)(split, in_place ? z : x, z, w, dir);
            else PF(transform)(split, in_place ? z : x, z, w, dir);
          }
          PF(destroy_setup)(split);
          for (k = 0; k < len; ++k) err += ((double)z[k] - y[k]) * ((double)z[k] - y[k]);
          if (!(err <= tol * tol * ref)) { /* also if err is NaN */
            printf("complex %d, split setting %d, mode %d: radix 8 is off by %g\n", N, c, mode, sqrt(err / ref));
            ret = 1;
          }
          if (kind == 4 ? memcmp(y, z, bytes) : kind && memcmp(first, z, bytes)) {
            printf("complex %d, split setting %d, mode %d: other bits than %s\n", N, c, mode, kind == 4 ? "without a split" : "with a sweep per level");
            ret = 1;
          }
          if (kind == 0) {
            memcpy(first, z, bytes);
            other_bits |= memcmp(y, z, bytes) != 0;
          }
        }
      }
    }
    PF(aligned_free)(x); PF(aligned_free)(y); PF(aligned_free)(z); PF(aligned_free)(w); PF(aligned_free)(first);
    PF(destroy_setup)(whole);
  }
  if (g_expect_split_radix8 && SPLIT_RADIX8 && !other_bits) {
    printf("split radix 8: no transform had it\n");
    ret = 1;
  }
  if (!SPLIT_TRANSFORMS && other_bits) {
    printf("split radix 8: a transform had it, in a build without split transforms\n");
    ret = 1;
  }
  if (!ret) printf("split transforms that begin with radix 8 are right%s.\n", other_bits ? "" : " (this build has none)");
  return ret;
}

/* The row kernels and the [re | im] kernels of single precision at 256 bits
   (wide_rows_min_* and wide_rows_max_*, wide_ri_min_complex and
   wide_ri*_max_complex of the tuning; x86-64 builds with AVX2 and FMA) give
   the same bits as the four-lane loops: every length from 32 to 16384
   points with a factor 2^5 or more, transformed with them at every size and
   without them, both directions, ordered and not, also split; all with four
   lanes (eight_lanes_max_complex 0), whose loops these kernels replace.
   Elsewhere the fields do nothing and the two agree trivially. Only a build
   with PFFFT_ALL_KERNELS has the row kernels, so other builds leave them out
   here. The setups run the variant of --variant. Returns 1 on failure. */
static int test_rows_bits(void)
{
  static const char *what[] = { "the row kernels", "the [re | im] kernels" };
#if defined(PFFFT_ALL_KERNELS)
  const int first = 0;
#else
  const int first = 1;
#endif
  int n, a3, a5, k, split, kind, which, ret = 0, cases = 0;
  for (which = first; which < 2; ++which)
  for (split = 0; split < 2; ++split)
  for (kind = 0; kind < 2; ++kind)
  for (n = 32; n <= 16384; n *= 2)
  for (a3 = 1; n * a3 <= 16384; a3 *= 3)
  for (a5 = 1; n * a3 * a5 <= 16384; a5 *= 5) {
    int N = n * a3 * a5, len = kind ? 2 * N : N;
    pffft_tuning_t on, off;
    setup_t *s_on, *s_off;
    pffft_scalar *x, *y_on, *y_off, *w;
    PF(default_tuning)(&on, sizeof on);
    if (g_tuning) on.variant = g_tuning->variant;
    on.eight_lanes_max_complex = 0;
    if (split) on.split_max_real = on.split_max_complex = 1024;
    off = on;
    if (which == 0) {
      on.wide_rows_min_real = on.wide_rows_min_complex = 0;
      on.wide_rows_max_real = on.wide_rows_max_complex = (size_t)-1;
      off.wide_rows_min_real = off.wide_rows_min_complex = (size_t)-1;
    } else {
      on.wide_ri_min_complex = 0;
      on.wide_ri4_max_complex = on.wide_ri6_max_complex = on.wide_ri8_max_complex = (size_t)-1;
      off.wide_ri_min_complex = (size_t)-1;
    }
    s_on = PF(new_setup_tuned)(N, kind ? PFFFT_COMPLEX : PFFFT_REAL, &on);
    s_off = PF(new_setup_tuned)(N, kind ? PFFFT_COMPLEX : PFFFT_REAL, &off);
    /* every length here is valid in every build */
    if (!s_on || !s_off || (g_variant && strcmp(PF(variant_in_use)(s_on), g_variant) != 0)) {
      printf("%s %d: %s\n", kind ? "complex" : "real", N, s_on && s_off ? "not the forced SIMD variant" : "no setup");
      PF(destroy_setup)(s_on);
      PF(destroy_setup)(s_off);
      ret = 1;
      continue;
    }
    x = PF(aligned_malloc)((size_t)len * sizeof *x);
    y_on = PF(aligned_malloc)((size_t)len * sizeof *x);
    y_off = PF(aligned_malloc)((size_t)len * sizeof *x);
    w = PF(aligned_malloc)((size_t)len * sizeof *x);
    for (k = 0; k < len; ++k) x[k] = (pffft_scalar)(k * 7919 % 2003 - 1001) / 1001;
    for (k = 0; k < 4; ++k) {
      pffft_direction_t dir = k & 1 ? PFFFT_BACKWARD : PFFFT_FORWARD;
      if (k < 2) {
        PF(transform_ordered)(s_on, x, y_on, w, dir);
        PF(transform_ordered)(s_off, x, y_off, w, dir);
      } else {
        PF(transform)(s_on, x, y_on, w, dir);
        PF(transform)(s_off, x, y_off, w, dir);
      }
      if (memcmp(y_on, y_off, (size_t)len * sizeof *x)) {
        printf("%s %d%s, %s %s: %s changed the bits\n", kind ? "complex" : "real", N,
               split ? " (split)" : "", k & 1 ? "backward" : "forward", k < 2 ? "ordered" : "unordered",
               what[which]);
        ret = 1;
      }
    }
    cases++;
    PF(aligned_free)(x);
    PF(aligned_free)(y_on);
    PF(aligned_free)(y_off);
    PF(aligned_free)(w);
    PF(destroy_setup)(s_on);
    PF(destroy_setup)(s_off);
  }
  if (!ret) printf("the %s[re | im] kernels gave the same bits as the four-lane loops (%d setups)\n",
                   first ? "" : "row and ", cases);
  return ret;
}

/* --hash: one line per tuning and transform kind, a hash (FNV-1a, 64 bits) of
   the outputs of every length from 16 to 65536 points with no factors but 2,
   3 and 5: both directions, ordered and not, and zconvolve_accumulate. Two
   builds whose kernels do the same operations per element print the same
   lines: CI compares a build with the 256-bit kernels (x86-64, AVX2 and FMA,
   float) with one built with PFFFT_DISABLE_WIDE. Always the default tuning
   and variant (the other options do not apply), with four lanes
   (eight_lanes_max_complex 0): PFFFT_DISABLE_WIDE leaves out eight lanes too.
   No transform begins with radix 8, so that the hashes do not depend on the
   CPU. */
static unsigned long long hash_bytes(unsigned long long h, const void *p, size_t n)
{
  const unsigned char *b = (const unsigned char *)p;
  while (n--) h = (h ^ *b++) * 1099511628211ULL;
  return h;
}

static int print_hashes(void)
{
  static const char *names[] = { "default", "rows=all", "split", "whole-lines=all", "prefetch=all", "ri=all" };
  int t, kind, n, a3, a5, k;
  for (t = 0; t < 6; ++t)
  for (kind = 0; kind < 2; ++kind) {
    unsigned long long h = 14695981039346656037ULL;
    int lengths = 0;
    for (n = 16; n <= 65536; n *= 2)
    for (a3 = 1; n * a3 <= 65536; a3 *= 3)
    for (a5 = 1; n * a3 * a5 <= 65536; a5 *= 5) {
      int N = n * a3 * a5, len = kind ? 2 * N : N;
      pffft_tuning_t tu;
      setup_t *s;
      pffft_scalar *x, *y, *z, *w;
      PF(default_tuning)(&tu, sizeof tu);
      tu.eight_lanes_max_complex = 0;
      tu.split_radix8_min_complex = (size_t)-1;
      if (t == 1) {
        tu.wide_rows_min_real = tu.wide_rows_min_complex = 0;
        tu.wide_rows_max_real = tu.wide_rows_max_complex = (size_t)-1;
      } else if (t == 2) {
        tu.split_max_real = tu.split_max_complex = 1024;
      } else if (t == 3) {
        tu.whole_lines_min_real = tu.whole_lines_min_complex = 0;
      } else if (t == 4) {
        tu.prefetch_min_real = tu.prefetch_min_complex = 0;
      } else if (t == 5) {
        tu.wide_ri_min_complex = 0;
        tu.wide_ri4_max_complex = tu.wide_ri6_max_complex = tu.wide_ri8_max_complex = (size_t)-1;
      }
      s = PF(new_setup_tuned)(N, kind ? PFFFT_COMPLEX : PFFFT_REAL, &tu);
      if (!s) continue;
      x = PF(aligned_malloc)((size_t)len * sizeof *x);
      y = PF(aligned_malloc)((size_t)len * sizeof *x);
      z = PF(aligned_malloc)((size_t)len * sizeof *x);
      w = PF(aligned_malloc)((size_t)len * sizeof *x);
      if (!x || !y || !z || !w) {
        printf("out of memory at %d points\n", N);
        return 1;
      }
      for (k = 0; k < len; ++k) x[k] = (pffft_scalar)(k * 7919 % 2003 - 1001) / 1001;
      for (k = 0; k < 4; ++k) {
        pffft_direction_t dir = k & 1 ? PFFFT_BACKWARD : PFFFT_FORWARD;
        if (k < 2) PF(transform_ordered)(s, x, y, w, dir);
        else PF(transform)(s, x, y, w, dir);
        h = hash_bytes(h, y, (size_t)len * sizeof *y);
      }
      /* y holds the unordered backward transform of x: convolve it with x */
      memcpy(z, x, (size_t)len * sizeof *z);
      PF(zconvolve_accumulate)(s, x, y, z, (pffft_scalar)0.5);
      h = hash_bytes(h, z, (size_t)len * sizeof *z);
      lengths++;
      PF(aligned_free)(x);
      PF(aligned_free)(y);
      PF(aligned_free)(z);
      PF(aligned_free)(w);
      PF(destroy_setup)(s);
    }
    printf("%s %s %d lengths: %016llx\n", names[t], kind ? "complex" : "real", lengths, h);
    if (!lengths) return 1; /* no setup at all: nothing was compared */
  }
  return 0;
}

/* Options:
     --test-simd         only the tests of the SIMD macros; exits 77 (skipped)
                         in a build with one lane, which has no such tests
     --split             every setup splits arrays of more than 1 KiB, so that
                         the split transforms run at every size, as deep as
                         they go
     --prefetch=all      every pass prefetches (x86): the kernels with the
                         prefetches run at every size
     --prefetch=none     no pass prefetches
     --whole-lines=all   every pass that can store whole cache lines at a time
                         does: those kernels run at every size
     --whole-lines=none  no pass does
     --level-sweeps=all  every split transform moves its data into and out of
                         its blocks one split level at a time
     --level-sweeps=none every split transform does it in one sweep over all
                         levels where it can (with --split: at every size)
     --rows=all          the 256-bit row kernels (x86-64, AVX2 and FMA, float)
                         run at every size, in a build with PFFFT_ALL_KERNELS
     --rows=none         they never run
     --ri=all            the [re | im] kernels (x86-64, AVX2 and FMA, float)
                         run at every size
     --ri=none           they never run
     --variant=K         every setup runs the K-th SIMD variant built in, and
                         --test-simd tests its macros; exits 77 (skipped) if
                         this CPU cannot run it
     --eight-lanes       only test_eight_lanes(), which then fails if a setup
                         does not run eight lanes where the tuning allows them,
                         test_eight_lanes_split() and test_split_radix8()
     --split-radix8      only test_split_radix8(), which then fails if no
                         transform has radix 8 where the tuning asks for it
     --hash              only print the hashes of the outputs (print_hashes) */
int main(int argc, char **argv)
{
  static pffft_tuning_t tuning;
  int resTuning;
  int N, result, resN, resAll, i, k, resNextPw2, resIsPw2, resFFT;
  int resZconv;
  int resZacc;
  int resZP;

  int inp_power_of_two[] = { 1, 2, 3, 4, 5, 6, 7, 8,  9, 511, 512,  513 };
  int ref_power_of_two[] = { 1, 2, 4, 4, 8, 8, 8, 8, 16, 512, 512, 1024 };
  const int no_power_of_two[] = { 0, -1, -2, -512, INT_MIN };

  int testSimd = 0, variant = 0, hash = 0;

  for ( i = 1; i < argc; ++i ) {

    if (!strcmp(argv[i], "--test-simd")) {
      testSimd = 1;
      continue;
    }
    if (!strcmp(argv[i], "--hash")) {
      hash = 1;
      continue;
    }
    if (!strcmp(argv[i], "--eight-lanes")) {
      g_expect_eight_lanes = g_expect_split_radix8 = 1;
      continue;
    }
    if (!strcmp(argv[i], "--split-radix8")) {
      g_expect_split_radix8 = 1;
      continue;
    }
    if (!g_tuning) {
      PF(default_tuning)(&tuning, sizeof tuning);
    }
    if (!strcmp(argv[i], "--split")) {
      tuning.split_max_real = tuning.split_max_complex = 1024;
    } else if (!strcmp(argv[i], "--prefetch=all")) {
      tuning.prefetch_min_real = tuning.prefetch_min_complex = 0;
    } else if (!strcmp(argv[i], "--prefetch=none")) {
      tuning.prefetch_min_real = tuning.prefetch_min_complex = (size_t)-1;
    } else if (!strcmp(argv[i], "--whole-lines=all")) {
      tuning.whole_lines_min_real = tuning.whole_lines_min_complex = 0;
    } else if (!strcmp(argv[i], "--whole-lines=none")) {
      tuning.whole_lines_min_real = tuning.whole_lines_min_complex = (size_t)-1;
    } else if (!strcmp(argv[i], "--level-sweeps=all")) {
      tuning.split_level_sweeps_min_real = tuning.split_level_sweeps_min_complex = 0;
    } else if (!strcmp(argv[i], "--level-sweeps=none")) {
      tuning.split_level_sweeps_min_real = tuning.split_level_sweeps_min_complex = (size_t)-1;
    } else if (!strcmp(argv[i], "--rows=all")) {
      tuning.wide_rows_min_real = tuning.wide_rows_min_complex = 0;
      tuning.wide_rows_max_real = tuning.wide_rows_max_complex = (size_t)-1;
    } else if (!strcmp(argv[i], "--rows=none")) {
      tuning.wide_rows_min_real = tuning.wide_rows_min_complex = (size_t)-1;
    } else if (!strcmp(argv[i], "--ri=all")) {
      tuning.wide_ri_min_complex = 0;
      tuning.wide_ri4_max_complex = tuning.wide_ri6_max_complex = tuning.wide_ri8_max_complex = (size_t)-1;
    } else if (!strcmp(argv[i], "--ri=none")) {
      tuning.wide_ri_min_complex = (size_t)-1;
    } else if (!strncmp(argv[i], "--variant=", 10) && atoi(argv[i] + 10) >= 1) {
      tuning.variant = variant = atoi(argv[i] + 10);
    } else {
      fprintf(stderr, "unknown option %s\n", argv[i]);
      return 1;
    }
    g_tuning = &tuning;
  }

  if (variant) {
    /* the forced variant: built in, runnable here, and run by its setups */
    const char *name = PF(variant_name)(variant);
    setup_t *probe;
    if (!name) {
      printf("--variant=%d: the build has no variant %d\n", variant, variant);
      return 1;
    }
    probe = TEST_NEW_SETUP(64, PFFFT_REAL);
    if (!probe) {
      printf("--variant=%d: this CPU cannot run variant %d (%s): skipped\n", variant, variant, name);
      return 77;
    }
    if (strcmp(PF(variant_in_use)(probe), name) != 0) {
      printf("--variant=%d asks for %s, but the setup runs %s\n", variant, name, PF(variant_in_use)(probe));
      PF(destroy_setup)(probe);
      return 1;
    }
    PF(destroy_setup)(probe);
    g_variant = name;
    printf("SIMD variant %d: %s\n", variant, name);
  }

  if (testSimd) {
    int numErrs = variant ? VALIDATE_SIMD_VARIANT(variant, stdout) : VALIDATE_SIMD(stdout);
    if (numErrs == -2) {
      printf("--variant=%d: this CPU cannot run it: skipped\n", variant);
      return 77;
    }
    if (numErrs == -1) {
      printf("one lane, no SIMD macros to test: skipped\n");
      return 77;
    }
    fprintf( ( numErrs != 0 ? stderr : stdout ), "validate_pffft_simd_ex() returned %d errors!\n", numErrs);
    return ( numErrs > 0 ? 1 : 0 );
  }

  if (hash) return print_hashes();
  if (g_expect_eight_lanes) return test_eight_lanes() | test_eight_lanes_split() | test_split_radix8();
  if (g_expect_split_radix8) return test_split_radix8();

  resTuning = test_tuning() | test_rows_bits() | test_eight_lanes() | test_eight_lanes_split() | test_split_radix8() | test_cpu_describe();

  resNextPw2 = 0;
  resIsPw2 = 0;
  for ( k = 0; k < (sizeof(inp_power_of_two)/sizeof(inp_power_of_two[0])); ++k) {
    N = PF(next_power_of_two)(inp_power_of_two[k]);
    if (N != ref_power_of_two[k]) {
      resNextPw2 = 1;
      printf("pffft_next_power_of_two(%d) does deliver %d, which is not reference result %d!\n",
        inp_power_of_two[k], N, ref_power_of_two[k] );
    }

    result = PF(is_power_of_two)(inp_power_of_two[k]);
    if (inp_power_of_two[k] == ref_power_of_two[k]) {
      if (!result) {
        resIsPw2 = 1;
        printf("pffft_is_power_of_two(%d) delivers false; expected true!\n", inp_power_of_two[k]);
      }
    } else {
      if (result) {
        resIsPw2 = 1;
        printf("pffft_is_power_of_two(%d) delivers true; expected false!\n", inp_power_of_two[k]);
      }
    }
  }
  /* 0 and negative numbers are not powers of 2. */
  for ( k = 0; k < (int)(sizeof(no_power_of_two)/sizeof(no_power_of_two[0])); ++k) {
    if (PF(is_power_of_two)(no_power_of_two[k])) {
      resIsPw2 = 1;
      printf("pffft_is_power_of_two(%d) delivers true; expected false!\n", no_power_of_two[k]);
    }
  }
  if (!resNextPw2)
    printf("tests for pffft_next_power_of_two() succeeded successfully.\n");
  if (!resIsPw2)
    printf("tests for pffft_is_power_of_two() succeeded successfully.\n");

  /* powers of two exercise only the radix-4 codelets and the radix-8
     ones, which take the place of the radix-2 pass and a radix-4 one
     where N/SIMD_SZ has an odd power of two (with SIMD_SZ == 4, complex
     and real 32, 128, ..., 32768 and 160, 800, 4000; real also 12000).
     Where there is also a 3, a radix-6 pass takes the place of the
     radix-2 pass and a radix-3 one instead: in the complex transform at
     any size (96, 288, 480, 1152, 2592, 12000), in the real one while an
     array takes at most 32 KiB (96, 288, 480, 1152, 2592). The remaining
     sizes cover radix-3 and radix-5 in every position the factorization
     order {4,2,3,5} can put them: 3*2^k (96, 192), 5*2^k (160), 9*2^k
     (288, 576, 1152), 15*2^k (480, 960), 25*2^k (800, 1600), 81*32
     (2592), 125*32 (4000) and 375*32 (12000). In the real transform the
     radix-8 or radix-6 pass comes after the 3s and 5s, which then have an
     even ido (with SIMD_SZ == 4, 160 and 288); where N/SIMD_SZ has no
     lone 2, they have an odd one (960: a 3 at ido 5, 1600: a 5 at ido 5,
     192 and 576: a 3 at ido 1 and 3). All are multiples of 32, so they
     are valid REAL and COMPLEX sizes for every SIMD_SZ. */
  {
    static const int sizes[] = { 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536,
                                 96, 160, 192, 288, 480, 576, 800, 960, 1152, 1600, 2592, 4000, 12000 };
    resFFT = 0;
    for ( i = 0; i < (int)(sizeof(sizes)/sizeof(sizes[0])); ++i )
    {
      N = sizes[i];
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
  }
  /* the real radix-2 codelets, which run only where N/SIMD_SZ has a lone 2
     and no 4 to merge it into a radix-8 pass: never with SIMD_SZ == 4,
     where these sizes are not valid; with SIMD_SZ == 1, N = 2 mod 4 */
  {
    static const int sizes[] = { 150, 162, 250 };
    for ( i = 0; i < (int)(sizeof(sizes)/sizeof(sizes[0])); ++i )
    {
      N = sizes[i];
      if (!PF(is_valid_size)(N, PFFFT_REAL))
        continue;
      result = test(N, 0 /* cplx fft */, 1 /* useOrdered */);
      resN = result;
      resFFT |= result;
      result = test(N, 0 /* cplx fft */, 0 /* useOrdered */);
      resN |= result;
      resFFT |= result;
      if (!resN)
        printf("tests for real size %d succeeded successfully.\n", N);
    }
  }
  /* complex sizes whose N/SIMD_SZ has no factor 4, so that the last pass is
     a radix-3 or radix-5 one, whose rows have one element (ido == 1):
     a single pass (3, 5), a 3 after 5s (15, 45, 75, 135, 375, 1875),
     only 3s (9, 81), only 5s (25, 125) and a lone 2 with 5s, which stays
     a radix-2 pass (10, 50, 250). As a control, a lone 2 with a 3, which
     factorize_complex merges into a radix-6 pass at ido == 1 instead (6, 30).
     And 1, which takes no pass at all.
     Never with SIMD_SZ == 4, where these sizes are not valid; with
     SIMD_SZ == 1, any N = 2^a * 3^b * 5^c with a <= 1. */
  {
    static const int sizes[] = { 1, 3, 5, 6, 9, 10, 15, 25, 30,
                                 45, 50, 75, 81, 125, 135, 250, 375, 1875 };
    for ( i = 0; i < (int)(sizeof(sizes)/sizeof(sizes[0])); ++i )
    {
      N = sizes[i];
      if (!PF(is_valid_size)(N, PFFFT_COMPLEX))
        continue;
      result = test(N, 1 /* cplx fft */, 1 /* useOrdered */);
      resN = result;
      resFFT |= result;
      result = test(N, 1 /* cplx fft */, 0 /* useOrdered */);
      resN |= result;
      resFFT |= result;
      if (!resN)
        printf("tests for complex size %d succeeded successfully.\n", N);
    }
  }

  if (!resFFT) {
    printf("all pffft transform tests (FORWARD/BACKWARD, REAL/COMPLEX, " PREC_NAME ") succeeded successfully.\n");
  }

  resZconv = test_zconvolve_unscaled(64);
  if (!resZconv)
    printf("zconvolve unscaled tests succeeded successfully.\n");

  /* N = 32 is the smallest valid size: Ncvec == 4, i.e. two iterations
     of the unrolled-by-two inner loop -- the trip-count edge case */
  resZacc = test_zconvolve_impulse(32, 0);
  resZacc |= test_zconvolve_impulse(32, 1);
  resZacc |= test_zconvolve_impulse(256, 0);
  resZacc |= test_zconvolve_impulse(256, 1);
  resZacc |= test_zconvolve_accumulate(32, 0);
  resZacc |= test_zconvolve_accumulate(32, 1);
  resZacc |= test_zconvolve_accumulate(256, 0);
  resZacc |= test_zconvolve_accumulate(256, 1);
  resZacc |= test_zconvolve_no_accu(64, 0);
  resZacc |= test_zconvolve_no_accu(64, 1);
  if (!resZacc)
    printf("zconvolve impulse and accumulate tests succeeded successfully.\n");

  resZP = test_zerophase(64);
  if (!resZP)
    printf("zero-phase convolution tests succeeded successfully.\n");

  resAll = resNextPw2 | resIsPw2 | resFFT | resZconv | resZacc | resZP | resTuning;
  if (!resAll)
    printf("all tests succeeded successfully.\n");
  else
    printf("there are failed tests!\n");

  return resAll;
}

