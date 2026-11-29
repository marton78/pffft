/* pffastconv with PFFASTCONV_DIRECT_INP and PFFASTCONV_DIRECT_OUT, which
   test_pffastconv does not set, against a plain convolution */

#include "pffft/pffastconv.h"

#include <math.h>
#include <stdio.h>

#define FILTER_LEN 16
#define BLOCK_LEN 64

static int test(int flags, const char *name) {
  float h[FILTER_LEN];
  int blockLen = BLOCK_LEN, numOut, i, k, errors = 0;
  PFFASTCONV_Setup *s;
  float *x, *y;

  for (k = 0; k < FILTER_LEN; ++k)
    h[k] = (float)(k % 3) - 0.75f;
  s = pffastconv_new_setup(h, FILTER_LEN, &blockLen, flags);
  if (!s) {
    printf("%s: no setup\n", name);
    return 1;
  }
  /* DIRECT_INP: aligned input of blockLen samples; DIRECT_OUT: aligned output of as many */
  x = (float *)pffastconv_malloc(blockLen * sizeof(float));
  y = (float *)pffastconv_malloc(blockLen * sizeof(float));
  for (i = 0; i < blockLen; ++i)
    x[i] = (float)((i * 7) % 11) - 5.f;

  numOut = pffastconv_apply(s, x, blockLen, y, 1);
  if (numOut != blockLen - FILTER_LEN + 1) {
    printf("%s: %d outputs, expected %d\n", name, numOut, blockLen - FILTER_LEN + 1);
    ++errors;
  }
  for (i = 0; i < numOut; ++i) {
    double ref = 0;
    for (k = 0; k < FILTER_LEN; ++k)
      ref += (double)x[i + k] * h[FILTER_LEN - 1 - k];
    if (fabs(y[i] - ref) > 1e-4) {
      printf("%s: y[%d] = %g, expected %g\n", name, i, y[i], ref);
      ++errors;
      break;
    }
  }
  pffastconv_free(y);
  pffastconv_free(x);
  pffastconv_destroy_setup(s);
  return errors;
}

int main(void) {
  int errors = 0;
  errors += test(0, "no flags");
  errors += test(PFFASTCONV_DIRECT_INP, "DIRECT_INP");
  errors += test(PFFASTCONV_DIRECT_OUT, "DIRECT_OUT");
  errors += test(PFFASTCONV_DIRECT_INP | PFFASTCONV_DIRECT_OUT, "DIRECT_INP|DIRECT_OUT");
  printf("%s\n", errors ? "FAILED" : "passed");
  return errors ? 1 : 0;
}
