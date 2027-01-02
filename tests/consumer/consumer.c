/* A C program that uses the installed pffft as a consumer would: every
   function of the public headers (pffft.h, pffft_double.h, pffastconv.h)
   is referenced, so that the link needs each of them, and a round trip of
   each precision and a convolution run. check_consumers.cmake builds it
   with CMake (an installed package, add_subdirectory, in a project of C
   alone and in one of C and C++) and with the C compiler alone, and checks
   that the headers export no function that this file does not reference. */
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "pffft/pffft.h"
#include "pffft/pffft_double.h"
#include "pffft/pffastconv.h"

typedef void (*any_fn)(void);

/* every exported function, by its address; volatile, so that an optimising
   compiler has to read the table and keeps every reference */
static const volatile any_fn exported[] = {
  /* pffft.h, pffft_types.h */
  (any_fn)pffft_new_setup, (any_fn)pffft_new_setup_tuned, (any_fn)pffft_destroy_setup,
  (any_fn)pffft_transform, (any_fn)pffft_transform_ordered, (any_fn)pffft_zreorder,
  (any_fn)pffft_zconvolve_accumulate, (any_fn)pffft_zconvolve_no_accu, (any_fn)pffft_zconvolve_scale,
  (any_fn)pffft_zconvolve, (any_fn)pffft_zconvert_zp, (any_fn)pffft_zconvolve_zp,
  (any_fn)pffft_simd_size, (any_fn)pffft_simd_arch, (any_fn)pffft_default_variant,
  (any_fn)pffft_variant_in_use, (any_fn)pffft_variant_name, (any_fn)pffft_default_tuning,
  (any_fn)pffft_cpu_describe, (any_fn)pffft_min_fft_size, (any_fn)pffft_is_valid_size,
  (any_fn)pffft_nearest_transform_size, (any_fn)pffft_next_power_of_two, (any_fn)pffft_is_power_of_two,
  (any_fn)pffft_aligned_malloc, (any_fn)pffft_aligned_free,
  /* pffft_double.h */
  (any_fn)pffftd_new_setup, (any_fn)pffftd_new_setup_tuned, (any_fn)pffftd_destroy_setup,
  (any_fn)pffftd_transform, (any_fn)pffftd_transform_ordered, (any_fn)pffftd_zreorder,
  (any_fn)pffftd_zconvolve_accumulate, (any_fn)pffftd_zconvolve_no_accu, (any_fn)pffftd_zconvolve_scale,
  (any_fn)pffftd_zconvolve, (any_fn)pffftd_zconvert_zp, (any_fn)pffftd_zconvolve_zp,
  (any_fn)pffftd_simd_size, (any_fn)pffftd_simd_arch, (any_fn)pffftd_default_variant,
  (any_fn)pffftd_variant_in_use, (any_fn)pffftd_variant_name, (any_fn)pffftd_default_tuning,
  (any_fn)pffftd_cpu_describe, (any_fn)pffftd_min_fft_size, (any_fn)pffftd_is_valid_size,
  (any_fn)pffftd_nearest_transform_size, (any_fn)pffftd_next_power_of_two, (any_fn)pffftd_is_power_of_two,
  (any_fn)pffftd_aligned_malloc, (any_fn)pffftd_aligned_free,
  /* pffastconv.h */
  (any_fn)pffastconv_new_setup, (any_fn)pffastconv_destroy_setup, (any_fn)pffastconv_apply,
  (any_fn)pffastconv_malloc, (any_fn)pffastconv_free, (any_fn)pffastconv_simd_size,
};

#define N 64

static int round_trip_float(void)
{
  PFFFT_Setup *s = pffft_new_setup(N, PFFFT_REAL);
  float *x = (float *)pffft_aligned_malloc(N * sizeof(float));
  float *y = (float *)pffft_aligned_malloc(N * sizeof(float));
  float *w = (float *)pffft_aligned_malloc(N * sizeof(float));
  int k, bad = !s || !x || !y || !w;
  if (!bad) {
    for (k = 0; k < N; ++k)
      x[k] = (float)(k % 7) - 3.0f;
    pffft_transform_ordered(s, x, y, w, PFFFT_FORWARD);
    pffft_transform_ordered(s, y, y, w, PFFFT_BACKWARD);
    for (k = 0; k < N; ++k)
      bad |= !(fabsf(y[k] / N - x[k]) <= 1e-4f); /* true for NaN */
  }
  pffft_aligned_free(w);
  pffft_aligned_free(y);
  pffft_aligned_free(x);
  if (s)
    pffft_destroy_setup(s);
  return bad;
}

static int round_trip_double(void)
{
  PFFFTD_Setup *s = pffftd_new_setup(N, PFFFT_COMPLEX);
  double *x = (double *)pffftd_aligned_malloc(2 * N * sizeof(double));
  double *y = (double *)pffftd_aligned_malloc(2 * N * sizeof(double));
  int k, bad = !s || !x || !y;
  if (!bad) {
    for (k = 0; k < 2 * N; ++k)
      x[k] = (double)(k % 5) - 2.0;
    pffftd_transform(s, x, y, NULL, PFFFT_FORWARD);
    pffftd_transform(s, y, y, NULL, PFFFT_BACKWARD);
    for (k = 0; k < 2 * N; ++k)
      bad |= !(fabs(y[k] / N - x[k]) <= 1e-12); /* true for NaN */
  }
  pffftd_aligned_free(y);
  pffftd_aligned_free(x);
  if (s)
    pffftd_destroy_setup(s);
  return bad;
}

static int convolution(void)
{
  float h[3] = { 0.5f, 0.25f, 0.25f };
  int block = 64, k, bad;
  PFFASTCONV_Setup *s = pffastconv_new_setup(h, 3, &block, 0);
  float *in = (float *)pffastconv_malloc(256 * sizeof(float));
  float *out = (float *)pffastconv_malloc(256 * sizeof(float));
  bad = !s || !in || !out;
  if (!bad) {
    for (k = 0; k < 256; ++k)
      in[k] = 1.0f;
    bad = pffastconv_apply(s, in, 256, out, 1) <= 0;
  }
  pffastconv_free(out);
  pffastconv_free(in);
  if (s)
    pffastconv_destroy_setup(s);
  return bad;
}

int main(void)
{
  char cpu[128];
  size_t n = sizeof exported / sizeof exported[0], k;
  int bad = 0;
  for (k = 0; k < n; ++k)
    bad |= exported[k] == 0;
  pffft_cpu_describe(cpu, (int)sizeof cpu);
  bad |= round_trip_float();
  bad |= round_trip_double();
  bad |= convolution();
  printf("%s: %d functions; float %s (%d lanes), double %s; %s\n", bad ? "FAILED" : "ok", (int)n,
         pffft_simd_arch(), pffft_simd_size(), pffftd_simd_arch(), cpu);
  return bad;
}
