/* pffastconv_apply() against a plain convolution, for every combination of
   PFFASTCONV_DIRECT_INP, PFFASTCONV_DIRECT_OUT, PFFASTCONV_CPLX_INP_OUT,
   PFFASTCONV_CPLX_SINGLE_FFT and PFFASTCONV_CORRELATION, with and without
   applyFlush. test_pffastconv does not set the direct flags. A setup with
   PFFASTCONV_CPLX_FILTER, which the library does not implement, must fail.

   The buffers have the smallest sizes that pffastconv.h allows. Guard values
   lie before and after both of them:
   - The guards of the input are NaN. A transform that reads one of them gives
     NaN in its outputs.
   - The guards of the output must keep their value. */

#include "pffft/pffastconv.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define FILTER_LEN 16
#define BLOCK_LEN 64
#define GUARD 512 /* floats; four blocks of complex samples */
#define GUARD_VALUE -12345.f

/* n input samples (complex ones if flags say so); both buffers start
   misalign floats after an aligned address */
static int test(int flags, int n, int applyFlush, int misalign) {
  const int cplx = (flags & PFFASTCONV_CPLX_INP_OUT) != 0, c = cplx ? 2 : 1;
  const int most = n < FILTER_LEN ? 0 : n - FILTER_LEN + 1; /* the most outputs of n inputs */
  float h[FILTER_LEN];
  int blockLen = BLOCK_LEN, inSize, outSize, expected, numOut, i, k, errors = 0;
  PFFASTCONV_Setup *s;
  float *xbuf, *ybuf, *x, *y;

  for (k = 0; k < FILTER_LEN; ++k)
    h[k] = (float)(k % 3) - 0.75f + 0.125f * k;
  s = pffastconv_new_setup(h, FILTER_LEN, &blockLen, flags);
  if (!s) {
    printf("flags %d: no setup\n", flags);
    return 1;
  }
  /* the direct flags ask for a whole block; complex samples ignore them */
  inSize = c * ((flags & PFFASTCONV_DIRECT_INP) && !cplx ? blockLen : n);
  outSize = c * ((flags & PFFASTCONV_DIRECT_OUT) && !cplx ? blockLen : most);
  /* without applyFlush: whole blocks only */
  k = blockLen - FILTER_LEN + 1;
  expected = applyFlush ? most : n < blockLen ? 0 : ((n - blockLen) / k + 1) * k;

  xbuf = (float *)pffastconv_malloc((inSize + 2 * GUARD + 1) * sizeof(float));
  ybuf = (float *)pffastconv_malloc((outSize + 2 * GUARD + 1) * sizeof(float));
  if (!xbuf || !ybuf) {
    printf("out of memory\n");
    return 1;
  }
  memset(xbuf, 0xff, (inSize + 2 * GUARD + 1) * sizeof(float)); /* NaN */
  for (i = 0; i < outSize + 2 * GUARD + 1; ++i)
    ybuf[i] = GUARD_VALUE;
  x = xbuf + GUARD + misalign;
  y = ybuf + GUARD + misalign;
  for (i = 0; i < inSize; ++i)
    x[i] = i < c * n ? (float)((i * 7) % 11) - 5.f : 0.f;

  numOut = pffastconv_apply(s, x, n, y, applyFlush);
  if (numOut != expected) {
    printf("flags %d, %d inputs, applyFlush %d, misalign %d: %d outputs, expected %d\n",
           flags, n, applyFlush, misalign, numOut, expected);
    ++errors;
  }
  for (i = 0; i < c * expected; ++i) {
    double ref = 0;
    for (k = 0; k < FILTER_LEN; ++k)
      ref += (double)x[i + c * k] * h[(flags & PFFASTCONV_CORRELATION) ? k : FILTER_LEN - 1 - k];
    if (!(fabs(y[i] - ref) <= 1e-4)) { /* true for NaN */
      printf("flags %d, %d inputs, applyFlush %d, misalign %d: y[%d] = %g, expected %g\n",
             flags, n, applyFlush, misalign, i, y[i], ref);
      ++errors;
      break;
    }
  }
  for (i = 0; i < outSize + 2 * GUARD + 1; ++i) {
    const float *p = ybuf + i;
    if ((p < y || p >= y + outSize) && *p != GUARD_VALUE) {
      printf("flags %d, %d inputs, applyFlush %d, misalign %d: wrote y[%d] of %d floats\n",
             flags, n, applyFlush, misalign, i - GUARD - misalign, outSize);
      ++errors;
      break;
    }
  }
  pffastconv_free(ybuf);
  pffastconv_free(xbuf);
  pffastconv_destroy_setup(s);
  return errors;
}

/* pffastconv_new_setup() returns NULL for a complex filter, with any flags */
static int test_complex_filter(void) {
  static const float h[2 * FILTER_LEN] = {1};
  int flags, errors = 0;
  for (flags = 0; flags < 2 * PFFASTCONV_CORRELATION; ++flags) {
    int blockLen = BLOCK_LEN;
    PFFASTCONV_Setup *s;
    if (!(flags & PFFASTCONV_CPLX_FILTER))
      continue;
    s = pffastconv_new_setup(h, FILTER_LEN, &blockLen, flags);
    if (s) {
      printf("flags %d: a setup for a complex filter\n", flags);
      ++errors;
      pffastconv_destroy_setup(s);
    }
  }
  return errors;
}

int main(void) {
  static const int lens[] = {0, 1, FILTER_LEN - 1, FILTER_LEN, FILTER_LEN + 1, 32, BLOCK_LEN - 1,
                             BLOCK_LEN, BLOCK_LEN + 1, 2 * BLOCK_LEN - FILTER_LEN + 1, 200};
  const int direct = PFFASTCONV_DIRECT_INP | PFFASTCONV_DIRECT_OUT;
  const int all = direct | PFFASTCONV_CPLX_INP_OUT | PFFASTCONV_CPLX_SINGLE_FFT | PFFASTCONV_CORRELATION;
  int flags, flush, i, tests = 0, errors = test_complex_filter();
  for (flags = 0; flags <= all; ++flags) {
    /* the caller has to keep the conditions of the direct flags */
    const int conditions = (flags & direct) && !(flags & PFFASTCONV_CPLX_INP_OUT);
    if (flags & ~all)
      continue;
    for (flush = 0; flush < 2; ++flush)
      for (i = 0; i < (int)(sizeof lens / sizeof lens[0]); ++i) {
        /* The direct flags allow one block at most. The setup's block is
           never shorter than BLOCK_LEN. */
        if (conditions && lens[i] > BLOCK_LEN)
          continue;
        errors += test(flags, lens[i], flush, 0);
        ++tests;
        if (!conditions) {
          errors += test(flags, lens[i], flush, 1);
          ++tests;
        }
      }
  }
  printf("%d tests, %s\n", tests, errors ? "FAILED" : "passed");
  return errors ? 1 : 0;
}
