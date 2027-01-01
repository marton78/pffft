/* benchmarks/code_size/main.c -- a small program with an FFT, for code_size.py.
 *
 * It transforms random numbers forward and backward, and checks both results.
 * fft.c has the calls of the FFT library. The size of this program, minus the
 * size of the same program with a fft.c that calls no library, is what the
 * library adds to a program.
 *
 * FFT_REAL asks for a real transform, FFT_COMPLEX for a complex one. A program
 * with both definitions does one after the other. FFT_F64 selects double.
 *
 * The program uses malloc(), so malloc() does not count as part of a library.
 * It uses no function of the math library and no printf(). A library that
 * needs them adds them to the program, if the program is linked with a static
 * C library.
 *
 * Exit status: 0 if the results are correct, 1 if the library has no such
 * transform, 2 if a result is wrong.
 */
#include <stdint.h>
#include <stdlib.h>

#include "fft.h"

/* volatile: the compiler must not build the program for one length */
static volatile int fft_length = 1024;

static double magnitude(double x) { return x < 0 ? -x : x; }

/* n values with the alignment that the strictest library wants (64 bytes). The
 * program ends soon, so nothing frees them. */
static scalar *new_array(size_t n)
{
  char *p = calloc(n * sizeof(scalar) + 64, 1);
  return p ? (scalar *)(p + (64 - (uintptr_t)p % 64)) : NULL;
}

/* Does y hold the spectrum of x, and z the values of x times a constant? The
 * libraries store a real spectrum in different ways. So this looks at what they
 * have in common: F(0) comes first, F(n/2) has one of three places, and the
 * energy of the spectrum is n times that of x. */
static int correct(const scalar *x, const scalar *y, const scalar *z, int n, int cplx)
{
  const double tolerance = sizeof(scalar) == 4 ? 1e-5 : 1e-13;
  const int parts = cplx ? 2 : 1, len = n * parts;
  double first[2] = {0, 0}, middle[2] = {0, 0}, energy = 0, spectrum = 0, product = 0, gain;
  int i, ok;
  for (i = 0; i < len; i++) {
    const int k = i / parts;
    first[i % parts] += x[i];
    middle[i % parts] += k % 2 ? -x[i] : x[i];
    energy += (double)x[i] * x[i];
    product += (double)x[i] * z[i];
  }
  for (i = 0; i < len + 2; i++) spectrum += (double)y[i] * y[i];
  if (cplx) {
    ok = magnitude(y[0] - first[0]) < tolerance * n && magnitude(y[1] - first[1]) < tolerance * n &&
         magnitude(y[n] - middle[0]) < tolerance * n && magnitude(y[n + 1] - middle[1]) < tolerance * n;
  } else {
    ok = magnitude(y[0] - first[0]) < tolerance * n &&
         (magnitude(y[1] - middle[0]) < tolerance * n || magnitude(y[n - 1] - middle[0]) < tolerance * n ||
          magnitude(y[n] - middle[0]) < tolerance * n);
    /* a real spectrum has each value only once, but F(-k) has the same energy as F(k) */
    spectrum = 2 * spectrum - first[0] * first[0] - middle[0] * middle[0];
  }
  if (!(magnitude(spectrum / (energy * n) - 1) < tolerance)) ok = 0;
  gain = product / energy; /* 1, n/2 or n, depending on the library */
  if (!(gain > 0.5)) ok = 0;
  for (i = 0; i < len; i++)
    if (!(magnitude(z[i] / gain - x[i]) < tolerance)) ok = 0;
  return ok;
}

/* One forward and one backward transform of n values; 0, 1 or 2 as the exit status */
static int round_trip(int n, int cplx)
{
  const int len = n * (cplx ? 2 : 1);
  uint32_t random = 1;
  fft_arrays a;
  scalar *x = new_array((size_t)len), *y = new_array((size_t)len + 2);
  const scalar *result;
  int i, ok;
  for (i = 0; i < 4; i++) a.buf[i] = new_array((size_t)len + 2);
  if (!x || !y || !a.buf[0] || !a.buf[1] || !a.buf[2] || !a.buf[3]) return 1;
  /* first the setup: with some libraries it writes into the arrays */
  if (fft_open(&a, n, cplx) != 0) return 1;
  for (i = 0; i < len; i++) {
    random = random * 1664525u + 1013904223u;
    a.buf[0][i] = x[i] = (scalar)((double)(random >> 8) / (1 << 23) - 1);
  }
  for (i = len; i < len + 2; i++) a.buf[0][i] = 0;
  result = fft_forward(&a, n, cplx);
  for (i = 0; i < len + 2; i++) y[i] = result[i];
  result = fft_backward(&a, n, cplx);
  ok = correct(x, y, result, n, cplx);
  fft_close(cplx);
  return ok ? 0 : 2;
}

int main(void)
{
  const int n = fft_length;
  int status = 0;
#ifdef FFT_REAL
  status = round_trip(n, 0);
#endif
#ifdef FFT_COMPLEX
  if (status == 0) status = round_trip(n, 1);
#endif
  return status;
}
