
#ifdef PFFFT_ENABLE_FLOAT
#include "pffft/pffft.h"
#endif


#ifdef PFFFT_ENABLE_DOUBLE
#include "pffft/pffft_double.h"
#endif

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>


/* Computes whether N is N_min * 2^a * 3^b * 5^c. Returns 1 if the library agrees:
   valid is what its is_valid_size() returned, and has_setup says whether it
   made a setup. Otherwise prints the numbers and returns 0. */
static int check_size(int N, int N_min, int valid, int has_setup)
{
  int R = N, f2 = 0, f3 = 0, f5 = 0, factorizable;
  while (R >= 5*N_min && (R % 5) == 0) {  R /= 5; ++f5; }
  while (R >= 3*N_min && (R % 3) == 0) {  R /= 3; ++f3; }
  while (R >= 2*N_min && (R % 2) == 0) {  R /= 2; ++f2; }
  factorizable = (R == N_min);
  if (valid == factorizable && has_setup == factorizable) /* valid must be 0 or 1 */
    return 1;
  fprintf(stderr, "N = %d is %sfactorizable into min(=%d), 2^%d, 3^%d, 5^%d (R = %d), but is_valid_size() returned %d and the fft setup was %ssuccessful\n",
      N, factorizable ? "" : "NOT ", N_min, f2, f3, f5, R, valid, has_setup ? "" : "UN");
  return 0;
}


/* Checks nearest(), the library's nearest_transform_size(). 7 * N_min is not
   valid; its neighbours are 6 * N_min and 8 * N_min. The largest length is
   2^26: above it, the function finds 2^26 as the lower length and 0 as the
   higher one. Returns 1 if all results are right. Otherwise prints the wrong
   ones and returns 0. */
static int check_nearest(int (*nearest)(int, pffft_transform_t, int), pffft_transform_t cplx, int N_min)
{
  const int N_max = 1 << 26;
  const int N_2_3_5 = 67184640; /* 2^11 * 3^8 * 5, the first such number above N_max */
  /* N, the result with higher == 0, and with higher == 1 */
  const int cases[][3] = {
    { 6*N_min,     6*N_min, 6*N_min },
    { 6*N_min + 1, 6*N_min, 8*N_min },
    { 7*N_min,     6*N_min, 8*N_min },
    { 8*N_min - 1, 6*N_min, 8*N_min },
    { 8*N_min,     8*N_min, 8*N_min },
    { N_min,       N_min,   N_min },
    { N_min - 1,   N_min,   N_min },
    { 0,           N_min,   N_min },
    { -1,          N_min,   N_min },
    { N_max,       N_max,   N_max },
    { N_max + 1,     N_max, 0 },
    { N_max + N_min, N_max, 0 },
    { N_2_3_5,       N_max, 0 },
    { 1 << 30,       N_max, 0 },
    { INT_MAX - 1,   N_max, 0 },
    { INT_MAX,       N_max, 0 },
  };
  int ok = 1;
  for (int i = 0; i < (int)(sizeof cases / sizeof cases[0]); ++i)
    for (int higher = 0; higher <= 1; ++higher)
    {
      const int got = nearest(cases[i][0], cplx, higher);
      if (got != cases[i][1 + higher])
      {
        fprintf(stderr, "nearest_transform_size(%d, %s, %d) returned %d, expected %d\n",
            cases[i][0], (cplx == PFFFT_REAL) ? "REAL" : "COMPLEX", higher, got, cases[i][1 + higher]);
        ok = 0;
      }
    }
  if (nearest(N_max - 1, cplx, 1) != N_max)
  {
    fprintf(stderr, "nearest_transform_size(%d, .., 1) returned another length than %d\n", N_max - 1, N_max);
    ok = 0;
  }
  return ok;
}


/* Checks valid(), the library's is_valid_size(), for lengths near the largest
   one, 2^26, and above it. All of them but the last three are N_min times
   factors of 2, 3 and 5. Returns 1 if all results are right. Otherwise prints
   the wrong ones and returns 0. */
static int check_valid_limit(int (*valid)(int, pffft_transform_t), pffft_transform_t cplx)
{
  const int cases[][2] = {
    { 66355200,      1 }, /* 2^15 * 3^4 * 5^2, below 2^26 */
    { 1 << 26,       1 },
    { 67184640,      0 }, /* 2^11 * 3^8 * 5 */
    { 1 << 27,       0 },
    { 1 << 30,       0 },
    { 2125764000,    0 }, /* 2^5 * 3^12 * 5^3 */
    { (1 << 26) - 1, 0 },
    { (1 << 26) + 1, 0 },
    { INT_MAX,       0 },
  };
  int ok = 1;
  for (int i = 0; i < (int)(sizeof cases / sizeof cases[0]); ++i)
  {
    const int got = valid(cases[i][0], cplx);
    if (got != cases[i][1])
    {
      fprintf(stderr, "is_valid_size(%d, %s) returned %d, expected %d\n",
          cases[i][0], (cplx == PFFFT_REAL) ? "REAL" : "COMPLEX", got, cases[i][1]);
      ok = 0;
    }
  }
  return ok;
}



#ifdef PFFFT_ENABLE_FLOAT
int test_float(int TL)
{
  PFFFT_Setup * S;

  for (int dir_i = 0; dir_i <= 1; ++dir_i)
  {
    for (int cplx_i = 0; cplx_i <= 1; ++cplx_i)
    {
      const pffft_transform_t cplx = (!cplx_i) ? PFFFT_REAL : PFFFT_COMPLEX;
      const int N_min = pffft_min_fft_size(cplx);
      const int N_max = N_min * 11 + N_min;
      int NTL = pffft_nearest_transform_size(TL, cplx, (!dir_i));
      double near_off = (NTL - TL) * 100.0 / (double)TL;

      fprintf(stderr, "testing float, %s, %s ..\tminimum transform %d; nearest transform for %d is %d (%.2f%% off)\n",
          (!dir_i) ? "FORWARD" : "BACKWARD", (!cplx_i) ? "REAL" : "COMPLEX", N_min, TL, NTL, near_off );

      /* step 0 when N_min == 1 (complex, SIMD_SZ==1): infinite loop */
      const int N_step = (N_min/2) ? (N_min/2) : 1;
      for (int N = (N_min/2); N <= N_max; N += N_step)
      {
        S = pffft_new_setup(N, cplx);
        const int has_setup = (S != NULL);
        if (S)
          pffft_destroy_setup(S);
        if (!check_size(N, N_min, pffft_is_valid_size(N, cplx), has_setup))
          return 1;
      }
      if (!check_valid_limit(pffft_is_valid_size, cplx))
        return 1;
      if (!check_nearest(pffft_nearest_transform_size, cplx, N_min))
        return 1;

    }
  }
  return 0;
}

#endif


#ifdef PFFFT_ENABLE_DOUBLE
int test_double(int TL)
{
  PFFFTD_Setup * S;
  for (int dir_i = 0; dir_i <= 1; ++dir_i)
  {
    for (int cplx_i = 0; cplx_i <= 1; ++cplx_i)
    {
      const pffft_transform_t cplx = (!cplx_i) ? PFFFT_REAL : PFFFT_COMPLEX;
      const int N_min = pffftd_min_fft_size(cplx);
      const int N_max = N_min * 11 + N_min;
      int NTL = pffftd_nearest_transform_size(TL, cplx, (!dir_i));
      double near_off = (NTL - TL) * 100.0 / (double)TL;

      fprintf(stderr, "testing double, %s, %s ..\tminimum transform %d; nearest transform for %d is %d (%.2f%% off)\n",
          (!dir_i) ? "FORWARD" : "BACKWARD", (!cplx_i) ? "REAL" : "COMPLEX", N_min, TL, NTL, near_off );

      /* step 0 when N_min == 1 (complex, SIMD_SZ==1): infinite loop */
      const int N_step = (N_min/2) ? (N_min/2) : 1;
      for (int N = (N_min/2); N <= N_max; N += N_step)
      {
        S = pffftd_new_setup(N, cplx);
        const int has_setup = (S != NULL);
        if (S)
          pffftd_destroy_setup(S);
        if (!check_size(N, N_min, pffftd_is_valid_size(N, cplx), has_setup))
          return 1;
      }
      if (!check_valid_limit(pffftd_is_valid_size, cplx))
        return 1;
      if (!check_nearest(pffftd_nearest_transform_size, cplx, N_min))
        return 1;

    }
  }
  return 0;
}

#endif



int main(int argc, char *argv[])
{
  int N = (1 < argc) ? atoi(argv[1]) : 2;

  int r = 0;
#ifdef PFFFT_ENABLE_FLOAT
  r = test_float(N);
  if (r)
    return r;
#endif

#ifdef PFFFT_ENABLE_DOUBLE
  r = test_double(N);
#endif

  return r;
}

