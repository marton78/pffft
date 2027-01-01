/* benchmarks/code_size/fft.h -- what main.c wants from a FFT library. fft.c has
 * it for every library.
 */
#ifndef PFFFT_BENCH_CODE_SIZE_FFT_H
#define PFFFT_BENCH_CODE_SIZE_FFT_H

#ifdef FFT_F64
typedef double scalar;
#else
typedef float scalar;
#endif

/* Four arrays for n real or complex values, and two more values. The input is
 * in buf[0]. A library may use all of them. */
typedef struct fft_arrays {
  scalar *buf[4];
} fft_arrays;

/* Makes what both directions need (setup, plan, tables). 0 if that worked. */
int fft_open(const fft_arrays *a, int n, int cplx);

/* Each returns the array that holds its result. */
const scalar *fft_forward(const fft_arrays *a, int n, int cplx);
const scalar *fft_backward(const fft_arrays *a, int n, int cplx);

void fft_close(int cplx);

#endif /* PFFFT_BENCH_CODE_SIZE_FFT_H */
