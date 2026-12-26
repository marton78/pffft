/* fastconv: times pffastconv_apply() for a few filters. Prints "filter,kind,ns per input sample", the best of many batches. */
#include <pffft/pffastconv.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec * 1e9 + t.tv_nsec;
}

int main(void) {
  static const int filters[] = {16, 64, 256, 1024, 4096};
  static const struct { const char *name; int flags; } kinds[] = {
    {"real", 0}, {"cplx", PFFASTCONV_CPLX_INP_OUT}, {"cplx single fft", PFFASTCONV_CPLX_INP_OUT | PFFASTCONV_CPLX_SINGLE_FFT}};
  enum { LENGTH = 65536 };
  float *in = pffastconv_malloc(2 * LENGTH * sizeof(float)), *out = pffastconv_malloc(2 * LENGTH * sizeof(float));
  float *h = pffastconv_malloc(4096 * sizeof(float));
  int f, k, i;
  for (i = 0; i < 2 * LENGTH; i++) in[i] = (float) (i * 7919 % 1000) / 1000 - 0.5f, out[i] = 0;
  for (i = 0; i < 4096; i++) h[i] = (float) (i * 31 % 17) / 17 - 0.5f;
  for (f = 0; f < 5; f++)
    for (k = 0; k < 3; k++) {
      int block = 0, done = 0;
      double best = 1e30, begin = now();
      PFFASTCONV_Setup *s = pffastconv_new_setup(h, filters[f], &block, kinds[k].flags);
      if (!s) return 1;
      while (now() - begin < 60e6) {
        double t = now();
        done = pffastconv_apply(s, in, LENGTH, out, 1);
        t = now() - t;
        if (t < best) best = t;
      }
      if (done <= 0) return 1;
      printf("%d,%s,%.5f\n", filters[f], kinds[k].name, best / done);
      pffastconv_destroy_setup(s);
    }
  return 0;
}
