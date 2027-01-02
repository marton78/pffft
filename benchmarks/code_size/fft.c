/* benchmarks/code_size/fft.c -- the calls of each FFT library, for main.c.
 *
 * The build defines one FFT_LIB_<library>, or FFT_LIB_NONE for the program
 * without an FFT. It calls each library as benchmarks/engines.c does for the
 * speed: pffft, FFTW and KISS FFT out of place, the others in place.
 *
 * A program with only real or only complex transforms must not contain the code
 * of the other ones. So CPLX is a constant there, and the compiler drops the
 * calls that the program never makes.
 */
#include <stddef.h>
#include <stdlib.h>

#include "fft.h"

#if defined(FFT_REAL) && defined(FFT_COMPLEX)
#define CPLX cplx
#elif defined(FFT_COMPLEX)
#define CPLX 1
#else
#define CPLX 0
#endif

#if defined(FFT_LIB_NONE)

int fft_open(const fft_arrays *a, int n, int cplx) { (void)a; (void)n; (void)cplx; return 0; }
const scalar *fft_forward(const fft_arrays *a, int n, int cplx) { (void)n; (void)cplx; return a->buf[0]; }
const scalar *fft_backward(const fft_arrays *a, int n, int cplx) { (void)n; (void)cplx; return a->buf[0]; }
void fft_close(int cplx) { (void)cplx; }

#elif defined(FFT_LIB_PFFFT)

#ifdef FFT_F64
#include <pffft/pffft_double.h>
#define PF(name) pffftd_##name
static PFFFTD_Setup *setup;
#else
#include <pffft/pffft.h>
#define PF(name) pffft_##name
static PFFFT_Setup *setup;
#endif

int fft_open(const fft_arrays *a, int n, int cplx)
{
  (void)a;
  (void)cplx;
  setup = PF(new_setup)(n, CPLX ? PFFFT_COMPLEX : PFFFT_REAL);
  return setup ? 0 : 1;
}

const scalar *fft_forward(const fft_arrays *a, int n, int cplx)
{
  (void)n;
  (void)cplx;
  PF(transform_ordered)(setup, a->buf[0], a->buf[1], a->buf[3], PFFFT_FORWARD);
  return a->buf[1];
}

const scalar *fft_backward(const fft_arrays *a, int n, int cplx)
{
  (void)n;
  (void)cplx;
  PF(transform_ordered)(setup, a->buf[1], a->buf[2], a->buf[3], PFFFT_BACKWARD);
  return a->buf[2];
}

void fft_close(int cplx)
{
  (void)cplx;
  PF(destroy_setup)(setup);
}

#elif defined(FFT_LIB_FFTW)

#include <fftw3.h>
#ifdef FFT_F64
#define FFTW(name) fftw_##name
#else
#define FFTW(name) fftwf_##name
#endif

static FFTW(plan) forward, backward;

int fft_open(const fft_arrays *a, int n, int cplx)
{
  void *x = a->buf[0], *y = a->buf[1], *z = a->buf[2];
  (void)cplx;
  if (CPLX) {
    forward = FFTW(plan_dft_1d)(n, x, y, FFTW_FORWARD, FFTW_ESTIMATE);
    backward = FFTW(plan_dft_1d)(n, y, z, FFTW_BACKWARD, FFTW_ESTIMATE);
  } else {
    forward = FFTW(plan_dft_r2c_1d)(n, x, y, FFTW_ESTIMATE);
    backward = FFTW(plan_dft_c2r_1d)(n, y, z, FFTW_ESTIMATE);
  }
  return forward && backward ? 0 : 1;
}

const scalar *fft_forward(const fft_arrays *a, int n, int cplx)
{
  (void)n;
  (void)cplx;
  FFTW(execute)(forward);
  return a->buf[1];
}

const scalar *fft_backward(const fft_arrays *a, int n, int cplx)
{
  (void)n;
  (void)cplx;
  FFTW(execute)(backward);
  return a->buf[2];
}

void fft_close(int cplx)
{
  (void)cplx;
  FFTW(destroy_plan)(forward);
  FFTW(destroy_plan)(backward);
}

#elif defined(FFT_LIB_KISSFFT)

#include <kiss_fft.h>
#include <kiss_fftr.h>

static void *forward, *backward; /* kiss_fft_cfg if CPLX, else kiss_fftr_cfg */

int fft_open(const fft_arrays *a, int n, int cplx)
{
  (void)a;
  (void)cplx;
  if (CPLX) {
    forward = kiss_fft_alloc(n, 0, NULL, NULL);
    backward = kiss_fft_alloc(n, 1, NULL, NULL);
  } else {
    forward = kiss_fftr_alloc(n, 0, NULL, NULL);
    backward = kiss_fftr_alloc(n, 1, NULL, NULL);
  }
  return forward && backward ? 0 : 1;
}

const scalar *fft_forward(const fft_arrays *a, int n, int cplx)
{
  void *x = a->buf[0], *y = a->buf[1];
  (void)n;
  (void)cplx;
  if (CPLX) kiss_fft(forward, x, y);
  else kiss_fftr(forward, x, y);
  return a->buf[1];
}

const scalar *fft_backward(const fft_arrays *a, int n, int cplx)
{
  void *y = a->buf[1], *z = a->buf[2];
  (void)n;
  (void)cplx;
  if (CPLX) kiss_fft(backward, y, z);
  else kiss_fftri(backward, y, z);
  return a->buf[2];
}

void fft_close(int cplx)
{
  (void)cplx;
  kiss_fft_free(forward);
  kiss_fft_free(backward);
}

#elif defined(FFT_LIB_POCKETFFT)

#ifdef FFT_F64
#include <pocketfft_double.h>
#define POCKET(head, tail) head##fft##tail
#else
#include <pocketfft_single.h>
#define POCKET(head, tail) head##ffts##tail
#endif

static POCKET(r, _plan) rplan; /* one of the two, by the kind of transform */
static POCKET(c, _plan) cplan;

int fft_open(const fft_arrays *a, int n, int cplx)
{
  (void)a;
  (void)cplx;
  if (CPLX) return (cplan = POCKET(make_c, _plan)((size_t)n)) ? 0 : 1;
  return (rplan = POCKET(make_r, _plan)((size_t)n)) ? 0 : 1;
}

const scalar *fft_forward(const fft_arrays *a, int n, int cplx)
{
  (void)n;
  (void)cplx;
  if (CPLX) (void)POCKET(c, _forward)(cplan, a->buf[0], 1);
  else (void)POCKET(r, _forward)(rplan, a->buf[0], 1);
  return a->buf[0];
}

const scalar *fft_backward(const fft_arrays *a, int n, int cplx)
{
  (void)n;
  (void)cplx;
  if (CPLX) (void)POCKET(c, _backward)(cplan, a->buf[0], 1);
  else (void)POCKET(r, _backward)(rplan, a->buf[0], 1);
  return a->buf[0];
}

void fft_close(int cplx)
{
  (void)cplx;
  if (CPLX) POCKET(destroy_c, _plan)(cplan);
  else POCKET(destroy_r, _plan)(rplan);
}

#elif defined(FFT_LIB_GREEN)

#include <fftext.h>

static long log2n;

int fft_open(const fft_arrays *a, int n, int cplx)
{
  (void)a;
  (void)cplx;
  for (log2n = 0; (1 << log2n) < n; log2n++) {}
  return fftInit(log2n) == 0 ? 0 : 1;
}

const scalar *fft_forward(const fft_arrays *a, int n, int cplx)
{
  (void)n;
  (void)cplx;
  if (CPLX) ffts(a->buf[0], log2n, 1);
  else rffts(a->buf[0], log2n, 1);
  return a->buf[0];
}

const scalar *fft_backward(const fft_arrays *a, int n, int cplx)
{
  (void)n;
  (void)cplx;
  if (CPLX) iffts(a->buf[0], log2n, 1);
  else riffts(a->buf[0], log2n, 1);
  return a->buf[0];
}

void fft_close(int cplx)
{
  (void)cplx;
  fftFree();
}

#elif defined(FFT_LIB_OOURA)

#include <ooura/fftxg.h>

static int *ip;   /* work area for the bit reversal; ip[0] == 0 asks for the tables */
static scalar *w; /* the table of cosines and sines */

int fft_open(const fft_arrays *a, int n, int cplx)
{
  int root = 1;
  (void)a;
  (void)cplx;
  while (root * root < n) root *= 2;
  ip = malloc((size_t)(2 + root) * sizeof(int));
  w = malloc((size_t)(n / 2) * sizeof(scalar));
  if (!ip || !w) return 1;
  ip[0] = 0; /* the first transform makes the tables */
  return 0;
}

const scalar *fft_forward(const fft_arrays *a, int n, int cplx)
{
  (void)cplx;
  if (CPLX) cdft(2 * n, -1, a->buf[0], ip, w);
  else rdft(n, 1, a->buf[0], ip, w);
  return a->buf[0];
}

const scalar *fft_backward(const fft_arrays *a, int n, int cplx)
{
  (void)cplx;
  if (CPLX) cdft(2 * n, 1, a->buf[0], ip, w);
  else rdft(n, -1, a->buf[0], ip, w);
  return a->buf[0];
}

void fft_close(int cplx)
{
  (void)cplx;
  free(ip);
  free(w);
}

#elif defined(FFT_LIB_FFTPACK)

#include "../fftpack.h"

static scalar *wsave;

int fft_open(const fft_arrays *a, int n, int cplx)
{
  (void)a;
  (void)cplx;
  wsave = malloc(((size_t)n * (CPLX ? 4 : 2) + 15 + 16) * sizeof(scalar));
  if (!wsave) return 1;
  if (CPLX) cffti(n, wsave);
  else rffti(n, wsave);
  return 0;
}

const scalar *fft_forward(const fft_arrays *a, int n, int cplx)
{
  (void)cplx;
  if (CPLX) cfftf(n, a->buf[0], wsave);
  else rfftf(n, a->buf[0], wsave);
  return a->buf[0];
}

const scalar *fft_backward(const fft_arrays *a, int n, int cplx)
{
  (void)cplx;
  if (CPLX) cfftb(n, a->buf[0], wsave);
  else rfftb(n, a->buf[0], wsave);
  return a->buf[0];
}

void fft_close(int cplx)
{
  (void)cplx;
  free(wsave);
}

#else
#error "define one of FFT_LIB_NONE, FFT_LIB_PFFFT, FFT_LIB_FFTW, FFT_LIB_KISSFFT, FFT_LIB_POCKETFFT, FFT_LIB_GREEN, FFT_LIB_OOURA, FFT_LIB_FFTPACK"
#endif
