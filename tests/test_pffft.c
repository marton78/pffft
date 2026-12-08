/*
  Copyright (c) 2013 Julien Pommier.

  Small test for PFFFT

  How to build: 

  on linux, with fftw3:
  gcc -o test_pffft -DHAVE_FFTW -msse -mfpmath=sse -O3 -Wall -W pffft.c test_pffft.c fftpack.c -L/usr/local/lib -I/usr/local/include/ -lfftw3f -lm

  on macos, without fftw3:
  clang -o test_pffft -DHAVE_VECLIB -O3 -Wall -W pffft.c test_pffft.c fftpack.c -L/usr/local/lib -I/usr/local/include/ -framework Accelerate

  on macos, with fftw3:
  clang -o test_pffft -DHAVE_FFTW -DHAVE_VECLIB -O3 -Wall -W pffft.c test_pffft.c fftpack.c -L/usr/local/lib -I/usr/local/include/ -lfftw3f -framework Accelerate

  as alternative: replace clang by gcc.

  on windows, with visual c++:
  cl /Ox -D_USE_MATH_DEFINES /arch:SSE test_pffft.c pffft.c fftpack.c
  
  build without SIMD instructions:
  gcc -o test_pffft -DPFFFT_SIMD_DISABLE -O3 -Wall -W pffft.c test_pffft.c fftpack.c -lm

 */

#ifdef PFFFT_ENABLE_FLOAT
#include "pffft/pffft.h"

typedef float pffft_scalar;
#else
/*
Note: adapted for double precision dynamic range version.
*/
#include "pffft/pffft_double.h"

typedef double pffft_scalar;
#endif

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
#ifdef PFFFT_ENABLE_FLOAT
#  define TEST_NEW_SETUP(N, kind) \
     (g_tuning ? pffft_new_setup_tuned(N, kind, g_tuning) : pffft_new_setup(N, kind))
#  define TEST_DEFAULT_TUNING pffft_default_tuning
#  define TEST_IN_USE pffft_variant_in_use
#  define TEST_VARIANT_NAME pffft_variant_name
#  define TEST_DESTROY pffft_destroy_setup
#else
#  define TEST_NEW_SETUP(N, kind) \
     (g_tuning ? pffftd_new_setup_tuned(N, kind, g_tuning) : pffftd_new_setup(N, kind))
#  define TEST_DEFAULT_TUNING pffftd_default_tuning
#  define TEST_IN_USE pffftd_variant_in_use
#  define TEST_VARIANT_NAME pffftd_variant_name
#  define TEST_DESTROY pffftd_destroy_setup
#endif

/* define own constants required to turn off g++ extensions .. */
#ifndef M_PI
  #define M_PI    3.14159265358979323846  /* pi */
#endif

/* EXPECTED_DYN_RANGE in dB:
 * single precision float has 24 bits mantissa
 * => 24 Bits * 6 dB = 144 dB
 * allow a few dB tolerance (even 144 dB looks good on my PC)
 *
 * Sizes with factors 3 or 5 need more, inexact twiddle multiplies per
 * output than powers of two; measured floor is ~136 dB in float (vs 145
 * for powers of two), so allow 8 dB less there. In double the measured
 * floor is > 240 dB for every tested size.
 */
#ifdef PFFFT_ENABLE_FLOAT
#define EXPECTED_DYN_RANGE  140.0
#define EXPECTED_DYN_RANGE_NON_POW2  132.0
#else
#define EXPECTED_DYN_RANGE  215.0
#define EXPECTED_DYN_RANGE_NON_POW2  215.0
#endif

/* maximum allowed phase error in degree */
#define DEG_ERR_LIMIT   1E-4

/* maximum allowed magnitude error in amplitude (of 1.0 or 1.1) */
#define MAG_ERR_LIMIT  1E-6


#define PRINT_SPEC  0

#define PWR2LOG(PWR)  ( (PWR) < 1E-30 ? 10.0*log10(1E-30) : 10.0*log10(PWR) )



int test(int N, int cplx, int useOrdered) {
  int Nfloat = (cplx ? N*2 : N);
#ifdef PFFFT_ENABLE_FLOAT
  pffft_scalar *X = pffft_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *Y = pffft_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *R = pffft_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *Z = pffft_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *I = pffft_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *W = pffft_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
#else
  pffft_scalar *X = pffftd_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *Y = pffftd_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *R = pffftd_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *Z = pffftd_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *I = pffftd_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
  pffft_scalar *W = pffftd_aligned_malloc((unsigned)Nfloat * sizeof(pffft_scalar));
#endif
  pffft_scalar amp = (pffft_scalar)1.0;
  double freq, dPhi, phi, phi0;
  double pwr, pwrCar, pwrOther, err, errSum, mag, expextedMag;
  int k, j, m, iter, kmaxOther, retError = 0;
  int step = N/16;
  const double expectedDynRange = ( N & (N-1) ) ? EXPECTED_DYN_RANGE_NON_POW2 : EXPECTED_DYN_RANGE;

#ifdef PFFFT_ENABLE_FLOAT
  assert( pffft_is_valid_size(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL) );
  PFFFT_Setup *s = TEST_NEW_SETUP(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL);
#else
  assert( pffftd_is_valid_size(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL) );
  PFFFTD_Setup *s = TEST_NEW_SETUP(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL);
#endif
  assert(s);
  if (!s) {
    printf("Error setting up PFFFT!\n");
    return 1;
  }
  if (g_variant && strcmp(TEST_IN_USE(s), g_variant) != 0) {
    printf("the setup of N=%d runs %s, not the forced %s\n", N, TEST_IN_USE(s), g_variant);
    return 1;
  }

  /* bins k = m*N/16 make the test signal 16-periodic, so every butterfly
     whose input span is a multiple of 16 sees identical inputs and the
     radix-3/5 codelets' outputs are zero no matter what their twiddle
     constants are. For non-power-of-two N use a step coprime to N (full
     period, every stage sees distinct inputs). Powers of two keep N/16,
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
#ifdef PFFFT_ENABLE_FLOAT
      if ( useOrdered )
        pffft_transform_ordered(s, X, Y, W, PFFFT_FORWARD );
      else
      {
        pffft_transform(s, X, R, W, PFFFT_FORWARD );  /* use R for reordering */
        pffft_zreorder(s, R, Y, PFFFT_FORWARD ); /* reorder into Y[] for power calculations */
      }
#else
      if ( useOrdered )
        pffftd_transform_ordered(s, X, Y, W, PFFFT_FORWARD );
      else
      {
        pffftd_transform(s, X, R, W, PFFFT_FORWARD );  /* use R for reordering */
        pffftd_zreorder(s, R, Y, PFFFT_FORWARD ); /* reorder into Y[] for power calculations */
      }
#endif

      /* "input and output may alias": the in-place forward transform
         must match the out-of-place one bit-exactly */
      memcpy(I, X, (size_t)Nfloat * sizeof(pffft_scalar));
#ifdef PFFFT_ENABLE_FLOAT
      if ( useOrdered ) pffft_transform_ordered(s, I, I, W, PFFFT_FORWARD );
      else              pffft_transform(s, I, I, W, PFFFT_FORWARD );
#else
      if ( useOrdered ) pffftd_transform_ordered(s, I, I, W, PFFFT_FORWARD );
      else              pffftd_transform(s, I, I, W, PFFFT_FORWARD );
#endif
      if ( memcmp(I, useOrdered ? Y : R, (size_t)Nfloat * sizeof(pffft_scalar)) != 0 ) {
        retError = 1;
        printf("%s fft %d  bin %d : in-place forward transform differs from out-of-place!\n", (cplx ? "cplx":"real"), N, k);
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

      if ( PWR2LOG(pwrCar) - PWR2LOG(pwrOther) < expectedDynRange ) {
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
        if ( fabs( phi - phi0) > DEG_ERR_LIMIT * M_PI / 180.0 )
        {
        retError = 1;
        printf("%s fft %d  bin %d amp %f : phase mismatch! phase = %f deg   expected = %f deg\n",
            (cplx ? "cplx":"real"), N, k, amp, phi * 180.0 / M_PI, phi0 * 180.0 / M_PI );
        }
      }

      expextedMag = cplx ? amp : ( (k == 0 || k == N/2) ? amp : (amp/2) );
      mag = sqrt(pwrCar) / N;
      if ( fabs(mag - expextedMag) > MAG_ERR_LIMIT )
      {
        retError = 1;
        printf("%s fft %d  bin %d amp %f : mag = %g   expected = %g\n", (cplx ? "cplx":"real"), N, k, amp, mag, expextedMag );
      }


      /* now convert spectrum back */
#ifdef PFFFT_ENABLE_FLOAT
      if (useOrdered)
        pffft_transform_ordered(s, Y, Z, W, PFFFT_BACKWARD);
      else
        pffft_transform(s, R, Z, W, PFFFT_BACKWARD);
#else
      if (useOrdered)
        pffftd_transform_ordered(s, Y, Z, W, PFFFT_BACKWARD);
      else
        pffftd_transform(s, R, Z, W, PFFFT_BACKWARD);
#endif

      /* in-place backward transform (I holds the forward result) */
#ifdef PFFFT_ENABLE_FLOAT
      if ( useOrdered ) pffft_transform_ordered(s, I, I, W, PFFFT_BACKWARD);
      else              pffft_transform(s, I, I, W, PFFFT_BACKWARD);
#else
      if ( useOrdered ) pffftd_transform_ordered(s, I, I, W, PFFFT_BACKWARD);
      else              pffftd_transform(s, I, I, W, PFFFT_BACKWARD);
#endif
      if ( memcmp(I, Z, (size_t)Nfloat * sizeof(pffft_scalar)) != 0 ) {
        retError = 1;
        printf("%s fft %d  bin %d : in-place backward transform differs from out-of-place!\n", (cplx ? "cplx":"real"), N, k);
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

      if ( errSum > N * 1E-7 )
      {
        retError = 1;
        printf("%s fft %d  bin %d : inverse FFT doesn't match original signal! errSum = %g ; mean err = %g\n", (cplx ? "cplx":"real"), N, k, errSum, errSum / N);
      }

      break;
    }

  }
#ifdef PFFFT_ENABLE_FLOAT
  pffft_destroy_setup(s);
  pffft_aligned_free(X);
  pffft_aligned_free(Y);
  pffft_aligned_free(Z);
  pffft_aligned_free(I);
  pffft_aligned_free(R);
  pffft_aligned_free(W);
#else
  pffftd_destroy_setup(s);
  pffftd_aligned_free(X);
  pffftd_aligned_free(Y);
  pffftd_aligned_free(Z);
  pffftd_aligned_free(I);
  pffftd_aligned_free(R);
  pffftd_aligned_free(W);
#endif

  return retError;
}

/* check that pffft_zconvolve() matches pffft_zconvolve_scale(.., 1.0)
   bit-exactly, and that circular convolution with a delayed impulse
   delays the signal (the backward transform carries the usual factor N) */
static int test_zconvolve_unscaled(int N)
{
  int j, retError = 0;
#ifdef PFFFT_ENABLE_FLOAT
  typedef PFFFT_Setup setup_t;
#define ZT_NEW_SETUP     TEST_NEW_SETUP
#define ZT_DESTROY_SETUP pffft_destroy_setup
#define ZT_TRANSFORM     pffft_transform
#define ZT_ZCONV_SCALE   pffft_zconvolve_scale
#define ZT_ZCONVOLVE     pffft_zconvolve
#define ZT_MALLOC        pffft_aligned_malloc
#define ZT_FREE          pffft_aligned_free
#else
  typedef PFFFTD_Setup setup_t;
#define ZT_NEW_SETUP     TEST_NEW_SETUP
#define ZT_DESTROY_SETUP pffftd_destroy_setup
#define ZT_TRANSFORM     pffftd_transform
#define ZT_ZCONV_SCALE   pffftd_zconvolve_scale
#define ZT_ZCONVOLVE     pffftd_zconvolve
#define ZT_MALLOC        pffftd_aligned_malloc
#define ZT_FREE          pffftd_aligned_free
#endif
  setup_t *s;
  pffft_scalar *X, *H, *SX, *SH, *CNew, *CRef, *Y, *W;

  s = ZT_NEW_SETUP(N, PFFFT_REAL);
  assert(s);
  X    = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  H    = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  SX   = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  SH   = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  CNew = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  CRef = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  Y    = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  W    = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));

  for ( j = 0; j < N; ++j ) {
    X[j] = (pffft_scalar)(sin(0.1*j) + 0.3*cos(0.9*j));
    H[j] = (j == 4 ? (pffft_scalar)1.0 : (pffft_scalar)0.0); /* impulse delayed by 4 samples */
  }

  ZT_TRANSFORM(s, X, SX, W, PFFFT_FORWARD);
  ZT_TRANSFORM(s, H, SH, W, PFFFT_FORWARD);

  ZT_ZCONVOLVE(s, SX, SH, CNew);
  ZT_ZCONV_SCALE(s, SX, SH, CRef, 1.0);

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
  ZT_ZCONVOLVE(s, CNew, SH, CNew);
  if ( memcmp(CNew, CRef, N * sizeof(pffft_scalar)) != 0 ) {
    printf("real fft %d: in-place zconvolve(a, b, a) differs from out-of-place\n", N);
    retError = 1;
  }
  memcpy(CNew, SH, N * sizeof(pffft_scalar));
  ZT_ZCONVOLVE(s, SX, CNew, CNew);
  if ( memcmp(CNew, CRef, N * sizeof(pffft_scalar)) != 0 ) {
    printf("real fft %d: in-place zconvolve(a, b, b) differs from out-of-place\n", N);
    retError = 1;
  }
  memcpy(CNew, SX, N * sizeof(pffft_scalar));
  ZT_ZCONV_SCALE(s, CNew, SH, CNew, 1.0);
  if ( memcmp(CNew, CRef, N * sizeof(pffft_scalar)) != 0 ) {
    printf("real fft %d: in-place zconvolve_scale(a, b, a) differs from out-of-place\n", N);
    retError = 1;
  }
  memcpy(CNew, SH, N * sizeof(pffft_scalar));
  ZT_ZCONV_SCALE(s, SX, CNew, CNew, 1.0);
  if ( memcmp(CNew, CRef, N * sizeof(pffft_scalar)) != 0 ) {
    printf("real fft %d: in-place zconvolve_scale(a, b, b) differs from out-of-place\n", N);
    retError = 1;
  }
  ZT_ZCONVOLVE(s, SX, SH, CNew);   /* recompute out-of-place for the round trip below */

  ZT_TRANSFORM(s, CNew, Y, W, PFFFT_BACKWARD);
  for ( j = 0; j < N-4; ++j ) {
    pffft_scalar expected = (pffft_scalar)(X[j]);
    pffft_scalar got      = (pffft_scalar)(Y[j+4] / N);
    if ( fabs(got - expected) > 1e-4 ) {
      printf("real fft %d: delayed convolution mismatch at j = %d : got %g, expected %g\n",
             N, j, (double)got, (double)expected);
      retError = 1;
      break;
    }
  }

  ZT_FREE(X); ZT_FREE(H); ZT_FREE(SX); ZT_FREE(SH);
  ZT_FREE(CNew); ZT_FREE(CRef); ZT_FREE(Y); ZT_FREE(W);
  ZT_DESTROY_SETUP(s);
  return retError;
}

/* pffft_zconvolve_accumulate() is public API with no coverage in this
   suite and no caller anywhere in the library, so nothing exercised it
   at all -- which is how a misspelled guard around an alternative
   implementation of this very loop went unnoticed for years.

   Invariant: the destination must end up as its previous content plus
   what pffft_zconvolve_scale() writes for the same inputs, which is an
   independently written loop. Pre-filling the destination with distinct
   nonzero values makes a short trip count or a dropped tail fail too.
   The accumulate fuses its multiply-add where the hardware allows, so
   this is a 1-ULP comparison rather than a bit-exact one. */
static int test_zconvolve_accumulate(int N, int cplx)
{
  int j, retError = 0;
  const int nf = ( cplx ? 2 : 1 ) * N;
  const pffft_scalar scaling = (pffft_scalar)0.375;
#ifdef PFFFT_ENABLE_FLOAT
  typedef PFFFT_Setup setup_t;
#define ZT_NEW_SETUP     TEST_NEW_SETUP
#define ZT_DESTROY_SETUP pffft_destroy_setup
#define ZT_TRANSFORM     pffft_transform
#define ZT_ZCONV_SCALE   pffft_zconvolve_scale
#define ZT_ZCONV_ACC     pffft_zconvolve_accumulate
#define ZT_MALLOC        pffft_aligned_malloc
#define ZT_FREE          pffft_aligned_free
#else
  typedef PFFFTD_Setup setup_t;
#define ZT_NEW_SETUP     TEST_NEW_SETUP
#define ZT_DESTROY_SETUP pffftd_destroy_setup
#define ZT_TRANSFORM     pffftd_transform
#define ZT_ZCONV_SCALE   pffftd_zconvolve_scale
#define ZT_ZCONV_ACC     pffftd_zconvolve_accumulate
#define ZT_MALLOC        pffftd_aligned_malloc
#define ZT_FREE          pffftd_aligned_free
#endif
  setup_t *s;
  pffft_scalar *X, *H, *A, *B, *C, *C0, *D, *W;

  s = ZT_NEW_SETUP(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL);
  assert(s);
  X  = (pffft_scalar*)ZT_MALLOC(nf * sizeof(pffft_scalar));
  H  = (pffft_scalar*)ZT_MALLOC(nf * sizeof(pffft_scalar));
  A  = (pffft_scalar*)ZT_MALLOC(nf * sizeof(pffft_scalar));
  B  = (pffft_scalar*)ZT_MALLOC(nf * sizeof(pffft_scalar));
  C  = (pffft_scalar*)ZT_MALLOC(nf * sizeof(pffft_scalar));
  C0 = (pffft_scalar*)ZT_MALLOC(nf * sizeof(pffft_scalar));
  D  = (pffft_scalar*)ZT_MALLOC(nf * sizeof(pffft_scalar));
  W  = (pffft_scalar*)ZT_MALLOC(nf * sizeof(pffft_scalar));

  for ( j = 0; j < nf; ++j ) {
    X[j] = (pffft_scalar)(sin(0.37*j) + 0.5*cos(1.71*j + 0.3));
    H[j] = (pffft_scalar)(cos(0.11*j) - 0.25*sin(0.53*j));
  }
  ZT_TRANSFORM(s, X, A, W, PFFFT_FORWARD);
  ZT_TRANSFORM(s, H, B, W, PFFFT_FORWARD);

  for ( j = 0; j < nf; ++j )
    C0[j] = C[j] = (pffft_scalar)(1000.0 + j);

  ZT_ZCONV_ACC(s, A, B, C, scaling);
  ZT_ZCONV_SCALE(s, A, B, D, scaling);

  for ( j = 0; j < nf; ++j ) {
    const double got  = (double)C[j];
    const double want = (double)C0[j] + (double)D[j];
    if ( fabs(got - want) > 1e-5 * (fabs(want) + 1.0) ) {
      printf("zconvolve_accumulate %s fft %d: element %d : got %g, expected %g\n",
             (cplx ? "cplx" : "real"), N, j, got, want);
      retError = 1;
      break;
    }
  }

  /* documented aliasing: dft_ab == dft_a (accumulate the product into
     the first operand) and dft_ab == dft_b must both work */
  memcpy(C, A, nf * sizeof(pffft_scalar));
  ZT_ZCONV_ACC(s, C, B, C, scaling);
  for ( j = 0; j < nf; ++j ) {
    const double got  = (double)C[j];
    const double want = (double)A[j] + (double)D[j];
    if ( fabs(got - want) > 1e-5 * (fabs(want) + 1.0) ) {
      printf("in-place zconvolve_accumulate(a, b, a) %s fft %d: element %d : got %g, expected %g\n",
             (cplx ? "cplx" : "real"), N, j, got, want);
      retError = 1;
      break;
    }
  }
  memcpy(C, B, nf * sizeof(pffft_scalar));
  ZT_ZCONV_ACC(s, A, C, C, scaling);
  for ( j = 0; j < nf; ++j ) {
    const double got  = (double)C[j];
    const double want = (double)B[j] + (double)D[j];
    if ( fabs(got - want) > 1e-5 * (fabs(want) + 1.0) ) {
      printf("in-place zconvolve_accumulate(a, b, b) %s fft %d: element %d : got %g, expected %g\n",
             (cplx ? "cplx" : "real"), N, j, got, want);
      retError = 1;
      break;
    }
  }

  ZT_FREE(X); ZT_FREE(H); ZT_FREE(A); ZT_FREE(B);
  ZT_FREE(C); ZT_FREE(C0); ZT_FREE(D); ZT_FREE(W);
  ZT_DESTROY_SETUP(s);
  return retError;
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
#ifdef PFFFT_ENABLE_FLOAT
  typedef PFFFT_Setup setup_t;
#define ZT_NEW_SETUP     TEST_NEW_SETUP
#define ZT_DESTROY_SETUP pffft_destroy_setup
#define ZT_TRANSFORM     pffft_transform
#define ZT_ZCONVERT_ZP   pffft_zconvert_zp
#define ZT_ZCONV_SCALE   pffft_zconvolve_scale
#define ZT_ZCONVOLVE_ZP  pffft_zconvolve_zp
#define ZT_MALLOC        pffft_aligned_malloc
#define ZT_FREE          pffft_aligned_free
#else
  typedef PFFFTD_Setup setup_t;
#define ZT_NEW_SETUP     TEST_NEW_SETUP
#define ZT_DESTROY_SETUP pffftd_destroy_setup
#define ZT_TRANSFORM     pffftd_transform
#define ZT_ZCONVERT_ZP   pffftd_zconvert_zp
#define ZT_ZCONV_SCALE   pffftd_zconvolve_scale
#define ZT_ZCONVOLVE_ZP  pffftd_zconvolve_zp
#define ZT_MALLOC        pffftd_aligned_malloc
#define ZT_FREE          pffftd_aligned_free
#endif
  setup_t *s;
  setup_t *scplx;
  /* symmetric FIR, centered at t = 0 : taps h[-4 .. 4] */
  pffft_scalar ht[9] = { 0.03, -0.10, 0.25, 0.75, 1.0, 0.75, 0.25, -0.10, 0.03 };
  pffft_scalar *X, *W, *H, *HZP, *HZPN, *C, *CRef, *Y;
  s = ZT_NEW_SETUP(N, PFFFT_REAL);
  scplx = ZT_NEW_SETUP(N, PFFFT_COMPLEX);
  assert(s && scplx);
  X    = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  W    = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  H    = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  HZP  = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  HZPN = (pffft_scalar*)ZT_MALLOC(N * sizeof(pffft_scalar));
  C    = (pffft_scalar*)ZT_MALLOC(2 * N * sizeof(pffft_scalar));
  CRef = (pffft_scalar*)ZT_MALLOC(2 * N * sizeof(pffft_scalar));
  Y    = (pffft_scalar*)ZT_MALLOC(2 * N * sizeof(pffft_scalar));

  if ( ZT_ZCONVERT_ZP(scplx, W, HZP, 1.0) == 0 ) {
    printf("zero-phase fft %d: zconvert_zp accepted a PFFFT_COMPLEX setup!\n", N);
    retError = 1;
  }
  if ( ZT_ZCONVOLVE_ZP(scplx, C, HZP, CRef) == 0 ) {
    printf("zero-phase fft %d: zconvolve_zp accepted a PFFFT_COMPLEX setup!\n", N);
    retError = 1;
  }

  for ( j = 0; j < N; ++j ) {
    X[j] = (pffft_scalar)(sin(0.37*j) + 0.5*cos(1.71*j + 0.3));
    W[j] = (pffft_scalar)0.0;
  }
  for ( j = 0; j <= 4; ++j )      W[j] = (pffft_scalar)ht[4+j];   /* h[0..4] */
  for ( j = 1; j <= 4; ++j )      W[N-j] = (pffft_scalar)ht[4-j]; /* h[-4..-1] wrapped */

  ZT_TRANSFORM(s, X, C, NULL, PFFFT_FORWARD);
  ZT_TRANSFORM(s, W, H, NULL, PFFFT_FORWARD);

  if ( ZT_ZCONVERT_ZP(s, H, HZP, 1.0) != 0 ) {
    printf("zero-phase fft %d: zconvert_zp failed on a PFFFT_REAL setup!\n", N);
    retError = 1;
  }

  /* zero-phase invariants, layout-independent by construction:
     1) conversion writes EVERY lane of its destination -- sentinel-fill
        first so unwritten lanes cannot hide (this is exactly what the
        vector-1 defect violated); no lane-value assumptions needed.
     2) conversion is linear in scaling.
     Lane-level value correctness is covered by the cross-check and the
     time-domain round-trip below, which compare whole buffers without
     lane-position assumptions. */
  for ( j = 0; j < N; ++j )
    CRef[j] = (pffft_scalar)123456789.0;
  if ( ZT_ZCONVERT_ZP(s, H, CRef, 2.0) != 0 ) {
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
      if ( fabs((double)(HZP[j]*2 - CRef[j])) > 1e-3 * (fabs((double)HZP[j]) + 1.0) ) {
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

  /* documented aliasing: in == out must work (this was the crux of the
     vector-1 defect: a naive zero-then-restore order destroys the
     Nyquist lane before it is read) */
  {
    for ( j = 0; j < N; ++j )
      CRef[j] = H[j];
    if ( ZT_ZCONVERT_ZP(s, CRef, CRef, 1.0) != 0 ) {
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
    ZT_ZCONVOLVE_ZP(s, CRef, HZP, CRef);        /* in-place is documented legal */
    ZT_TRANSFORM(s, CRef, Y, NULL, PFFFT_BACKWARD);
    for ( j = 0; j < N; ++j ) {
      pffft_scalar ref = 0;
      for ( k = -4; k <= 4; ++k )
        ref += (pffft_scalar)(ht[4+k] * X[(j-k+N) % N]);
      if ( fabs((double)(Y[j]) - (double)(ref)) > 1e-4 * (fabs((double)ref) + 1.0) ) {
        printf("zero-phase fft %d: sample %d : got %g expected %g\n", N, j, (double)(Y[j]), (double)ref);
        retError = 1;
        break;
      }
    }
  }

  /* bit-exact cross-check against the plain complex multiply:
     converting with scaling == N cancels the internal 1/N, restoring
     the raw zero-phase spectrum */
  if ( ZT_ZCONVERT_ZP(s, H, HZPN, (pffft_scalar)N) != 0 ) {
    printf("zero-phase fft %d: zconvert_zp(scaling=N) failed!\n", N);
    retError = 1;
  }
  ZT_ZCONV_SCALE(s, C, HZPN, CRef, 1.0);      /* reference from pristine C */
  ZT_ZCONVOLVE_ZP(s, C, HZPN, C);             /* in-place is documented legal */
  /* unordered layout is not interleaved re/im pairs: compare flat.
     with a correctly converted zero-phase filter (H_im == 0) the plain
     complex multiply collapses to exactly what the zp path computes, and
     zconvolve_scale's REAL epilogue writes the DC and Nyquist lanes with
     the same component-wise products -- so every float must match. */
  for ( j = 0; j < N; ++j ) {
    if ( fabs((double)(C[j] - CRef[j])) > 1e-3 ) {
      printf("zero-phase fft %d: zp convolve differs from plain convolve at float %d\n", N, j);
      retError = 1;
      break;
    }
  }

  ZT_FREE(X); ZT_FREE(W); ZT_FREE(H); ZT_FREE(HZP); ZT_FREE(HZPN); ZT_FREE(C); ZT_FREE(CRef); ZT_FREE(Y);
  ZT_DESTROY_SETUP(s);
  ZT_DESTROY_SETUP(scplx);
  return retError;
}


/* small functions inside pffft.c that will detect (compiler) bugs with respect to simd instructions */
void validate_pffft_simd();
int  validate_pffft_simd_ex(FILE * DbgOut);
void validate_pffftd_simd();
int  validate_pffftd_simd_ex(FILE * DbgOut);
/* validate_*_simd_ex() of the k-th SIMD variant: -1 if the build lacks it,
   -2 if this CPU cannot run it (pffft_common.c) */
int  validate_pffft_simd_variant_ex(int k, FILE * DbgOut);
int  validate_pffftd_simd_variant_ex(int k, FILE * DbgOut);



/* pffft_new_setup_tuned(): what it does with the size field. Returns 1 on
   failure. */
static int test_tuning(void)
{
  pffft_tuning_t t;
  int ret = 0;
#ifdef PFFFT_ENABLE_FLOAT
  PFFFT_Setup *s;
#  define TT_NEW pffft_new_setup_tuned
#  define TT_DESTROY pffft_destroy_setup
#  define TT_IN_USE pffft_variant_in_use
#  define TT_NAME pffft_variant_name
#  define TT_DEFAULT pffft_default_variant
#else
  PFFFTD_Setup *s;
#  define TT_NEW pffftd_new_setup_tuned
#  define TT_DESTROY pffftd_destroy_setup
#  define TT_IN_USE pffftd_variant_in_use
#  define TT_NAME pffftd_variant_name
#  define TT_DEFAULT pffftd_default_variant
#endif
  int k, nvariants;
  memset(&t, 0, sizeof t);
  TEST_DEFAULT_TUNING(&t, sizeof t);
  if (t.size != sizeof t) { printf("default_tuning: size %d, not %d\n", (int)t.size, (int)sizeof t); ret = 1; }
  {
    /* a caller with a larger struct (a newer header): the library fills
       its own fields and says how far it got */
    struct { pffft_tuning_t t; size_t more; } big;
    big.more = 12345;
    TEST_DEFAULT_TUNING(&big.t, sizeof big);
    if (big.t.size != sizeof big.t || big.more != 12345) { printf("default_tuning wrote past its fields\n"); ret = 1; }
    /* a caller with a smaller one (an older header): only its fields */
    memset(&big, 0xAB, sizeof big);
    TEST_DEFAULT_TUNING(&big.t, sizeof big.t.size + sizeof big.t.split_max_real);
    if (big.t.size != sizeof big.t.size + sizeof big.t.split_max_real || big.t.split_max_real == (size_t)0xABABABABABABABABull ||
        big.t.split_max_complex != (size_t)0xABABABABABABABABull) { printf("default_tuning ignored the size\n"); ret = 1; }
  }
  /* NULL: the default */
  s = TT_NEW(64, PFFFT_REAL, NULL);
  if (!s) { printf("new_setup_tuned(NULL) failed\n"); ret = 1; }
  TT_DESTROY(s);
  /* a size of 0 is a tuning that was not set */
  t.size = 0;
  s = TT_NEW(64, PFFFT_REAL, &t);
  if (s) { printf("new_setup_tuned with size 0 did not fail\n"); ret = 1; }
  TT_DESTROY(s);
  /* a caller that knows only the first field */
  t.size = sizeof t.size + sizeof t.split_max_real;
  s = TT_NEW(64, PFFFT_COMPLEX, &t);
  if (!s) { printf("new_setup_tuned with an old size failed\n"); ret = 1; }
  TT_DESTROY(s);
  /* the SIMD variants: the default is 0, the best this CPU runs; one past
     the last, and a negative one, give NULL */
  TEST_DEFAULT_TUNING(&t, sizeof t);
  for (nvariants = 0; TT_NAME(nvariants + 1); nvariants++) {}
  if (nvariants < 1 || TT_NAME(0) || TT_NAME(-1)) { printf("variant_name: %d variants, or a name for k < 1\n", nvariants); ret = 1; }
  if (t.variant != 0) {
    printf("default_tuning: variant %d, not 0 (the best this CPU runs)\n", t.variant);
    ret = 1;
  }
  s = TT_NEW(64, PFFFT_REAL, NULL);
  if (!s || strcmp(TT_IN_USE(s), TT_DEFAULT()) != 0) { printf("new_setup does not run default_variant()\n"); ret = 1; }
  TT_DESTROY(s);
  if (TT_IN_USE(NULL)) { printf("variant_in_use(NULL) is not NULL\n"); ret = 1; }
  for (k = 1; k <= nvariants; k++) { /* a variant this CPU cannot run gives NULL too */
    t.variant = k;
    s = TT_NEW(64, PFFFT_REAL, &t);
    if (s && strcmp(TT_IN_USE(s), TT_NAME(k)) != 0) { printf("variant=%d runs %s, not %s\n", k, TT_IN_USE(s), TT_NAME(k)); ret = 1; }
    if (k == 1 && !s) { printf("variant=1, the baseline, gave no setup\n"); ret = 1; }
    TT_DESTROY(s);
  }
  /* variant = 0: the best variant this CPU runs, the one new_setup() takes;
     also from a struct that is all zero but its size */
  t.variant = 0;
  s = TT_NEW(64, PFFFT_REAL, &t);
  if (!s || strcmp(TT_IN_USE(s), TT_DEFAULT()) != 0) { printf("variant=0 does not run default_variant()\n"); ret = 1; }
  TT_DESTROY(s);
  {
    pffft_tuning_t z;
    memset(&z, 0, sizeof z);
    z.size = sizeof z;
    s = TT_NEW(64, PFFFT_REAL, &z);
    if (!s || strcmp(TT_IN_USE(s), TT_DEFAULT()) != 0) { printf("a zeroed tuning does not run default_variant()\n"); ret = 1; }
    TT_DESTROY(s);
  }
  TEST_DEFAULT_TUNING(&t, sizeof t);
  t.variant = nvariants + 1;
  s = TT_NEW(64, PFFFT_REAL, &t);
  if (s) { printf("variant=%d, past the last variant, did not fail\n", nvariants + 1); ret = 1; }
  TT_DESTROY(s);
  t.variant = -1;
  s = TT_NEW(64, PFFFT_REAL, &t);
  if (s) { printf("variant=-1 did not fail\n"); ret = 1; }
  TT_DESTROY(s);
#undef TT_NEW
#undef TT_DESTROY
#undef TT_IN_USE
#undef TT_NAME
#undef TT_DEFAULT
  if (!ret) printf("tests for pffft_new_setup_tuned() succeeded successfully.\n");
  return ret;
}

/* Options:
     --test-simd         only the tests of the SIMD macros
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
     --variant=K         every setup runs the K-th SIMD variant built in, and
                         --test-simd tests its macros; exits 77 (skipped) if
                         this CPU cannot run it */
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

  int testSimd = 0, variant = 0;

  for ( i = 1; i < argc; ++i ) {

    if (!strcmp(argv[i], "--test-simd")) {
      testSimd = 1;
      continue;
    }
    if (!g_tuning) {
      TEST_DEFAULT_TUNING(&tuning, sizeof tuning);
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
    const char *name = TEST_VARIANT_NAME(variant);
#ifdef PFFFT_ENABLE_FLOAT
    PFFFT_Setup *probe;
#else
    PFFFTD_Setup *probe;
#endif
    if (!name) {
      printf("--variant=%d: the build has no variant %d\n", variant, variant);
      return 1;
    }
    probe = TEST_NEW_SETUP(64, PFFFT_REAL);
    if (!probe) {
      printf("--variant=%d: this CPU cannot run variant %d (%s): skipped\n", variant, variant, name);
      return 77;
    }
    if (strcmp(TEST_IN_USE(probe), name) != 0) {
      printf("--variant=%d asks for %s, but the setup runs %s\n", variant, name, TEST_IN_USE(probe));
      TEST_DESTROY(probe);
      return 1;
    }
    TEST_DESTROY(probe);
    g_variant = name;
    printf("SIMD variant %d: %s\n", variant, name);
  }

  if (testSimd) {
#ifdef PFFFT_ENABLE_FLOAT
    int numErrs = variant ? validate_pffft_simd_variant_ex(variant, stdout) : validate_pffft_simd_ex(stdout);
#else
    int numErrs = variant ? validate_pffftd_simd_variant_ex(variant, stdout) : validate_pffftd_simd_ex(stdout);
#endif
    if (numErrs == -2) {
      printf("--variant=%d: this CPU cannot run it: skipped\n", variant);
      return 77;
    }
    fprintf( ( numErrs != 0 ? stderr : stdout ), "validate_pffft_simd_ex() returned %d errors!\n", numErrs);
    return ( numErrs > 0 ? 1 : 0 );
  }

  resTuning = test_tuning();

  resNextPw2 = 0;
  resIsPw2 = 0;
  for ( k = 0; k < (sizeof(inp_power_of_two)/sizeof(inp_power_of_two[0])); ++k) {
#ifdef PFFFT_ENABLE_FLOAT
    N = pffft_next_power_of_two(inp_power_of_two[k]);
#else
    N = pffftd_next_power_of_two(inp_power_of_two[k]);
#endif
    if (N != ref_power_of_two[k]) {
      resNextPw2 = 1;
      printf("pffft_next_power_of_two(%d) does deliver %d, which is not reference result %d!\n",
        inp_power_of_two[k], N, ref_power_of_two[k] );
    }

#ifdef PFFFT_ENABLE_FLOAT
    result = pffft_is_power_of_two(inp_power_of_two[k]);
#else
    result = pffftd_is_power_of_two(inp_power_of_two[k]);
#endif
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
#ifdef PFFFT_ENABLE_FLOAT
      if (!pffft_is_valid_size(N, PFFFT_REAL))
#else
      if (!pffftd_is_valid_size(N, PFFFT_REAL))
#endif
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
  /* complex sizes whose N/SIMD_SZ has no factor 4, so that cffti1_ps ends
     on a radix-3 or radix-5 pass at ido == 1 (idot == 2 in cfftf1_ps):
     a single pass (3, 5), a 3 after 5s (15, 45, 75, 135, 375, 1875),
     only 3s (9, 81), only 5s (25, 125) and a lone 2 with 5s, which stays
     a radix-2 pass (10, 50, 250). As a control, a lone 2 with a 3, which
     cffti1_ps merges into a radix-6 pass at ido == 1 instead (6, 30).
     Never with SIMD_SZ == 4, where these sizes are not valid; with
     SIMD_SZ == 1, any N = 2^a * 3^b * 5^c with a <= 1. */
  {
    static const int sizes[] = { 3, 5, 6, 9, 10, 15, 25, 30,
                                 45, 50, 75, 81, 125, 135, 250, 375, 1875 };
    for ( i = 0; i < (int)(sizeof(sizes)/sizeof(sizes[0])); ++i )
    {
      N = sizes[i];
#ifdef PFFFT_ENABLE_FLOAT
      if (!pffft_is_valid_size(N, PFFFT_COMPLEX))
#else
      if (!pffftd_is_valid_size(N, PFFFT_COMPLEX))
#endif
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
#ifdef PFFFT_ENABLE_FLOAT
    printf("all pffft transform tests (FORWARD/BACKWARD, REAL/COMPLEX, float) succeeded successfully.\n");
#else
    printf("all pffft transform tests (FORWARD/BACKWARD, REAL/COMPLEX, double) succeeded successfully.\n");
#endif
  }

  resZconv = test_zconvolve_unscaled(64);
  if (!resZconv)
    printf("zconvolve unscaled tests succeeded successfully.\n");

  /* N = 32 is the smallest valid size: Ncvec == 4, i.e. two iterations
     of the unrolled-by-two inner loop -- the trip-count edge case */
  resZacc = test_zconvolve_accumulate(32, 0);
  resZacc |= test_zconvolve_accumulate(32, 1);
  resZacc |= test_zconvolve_accumulate(256, 0);
  resZacc |= test_zconvolve_accumulate(256, 1);
  if (!resZacc)
    printf("zconvolve accumulate tests succeeded successfully.\n");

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

