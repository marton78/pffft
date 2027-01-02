/* A small program for check_no_self_test and check_one_precision (CMakeLists.txt):
   a setup and a transform per precision. With CALL_SELF_TEST it calls the self-test
   of the SIMD operations too: the fixture, which check_no_self_test must fail on.
   A library for named lengths (PFFFT_LENGTHS) may lack the length N. This is no failure,
   because the checks only need the calls in the program. */
#ifdef PFFFT_ENABLE_FLOAT
#  include "pffft/pffft.h"
#endif
#ifdef PFFFT_ENABLE_DOUBLE
#  include "pffft/pffft_double.h"
#endif
#include <stdio.h>

#ifdef CALL_SELF_TEST
int validate_pffft_simd_ex(FILE *DbgOut);
int validate_pffftd_simd_ex(FILE *DbgOut);
#endif

#define N 64

int main(void) {
  int failed = 0;
#ifdef PFFFT_ENABLE_FLOAT
  PFFFT_Setup *s = pffft_new_setup(N, PFFFT_REAL);
  float *x = (float *)pffft_aligned_malloc(N * sizeof *x);
  if (s && x) {
    int k;
    for (k = 0; k < N; ++k) x[k] = 1;
    pffft_transform_ordered(s, x, x, NULL, PFFFT_FORWARD);
    failed |= x[0] != N || !pffft_variant_in_use(s);
  } else {
    failed = pffft_is_valid_size(N, PFFFT_REAL);
  }
  pffft_aligned_free(x);
  pffft_destroy_setup(s);
#  ifdef CALL_SELF_TEST
  failed |= validate_pffft_simd_ex(NULL) > 0;
#  endif
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  {
    PFFFTD_Setup *sd = pffftd_new_setup(N, PFFFT_REAL);
    double *xd = (double *)pffftd_aligned_malloc(N * sizeof *xd);
    if (sd && xd) {
      int k;
      for (k = 0; k < N; ++k) xd[k] = 1;
      pffftd_transform_ordered(sd, xd, xd, NULL, PFFFT_FORWARD);
      failed |= xd[0] != N || !pffftd_variant_in_use(sd);
    } else {
      failed |= pffftd_is_valid_size(N, PFFFT_REAL);
    }
    pffftd_aligned_free(xd);
    pffftd_destroy_setup(sd);
#  ifdef CALL_SELF_TEST
    failed |= validate_pffftd_simd_ex(NULL) > 0;
#  endif
  }
#endif
  return failed;
}
