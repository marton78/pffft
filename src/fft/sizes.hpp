/* The lengths that a transform can have, and the other functions of the API that take no
   setup. Also the constants M_PI, M_SQRT2 and M_SQRT1_2 for compilers whose math.h lacks them.

   Contract: The functions answer for the layout that takes every transform, never for eight
   lanes.

   Needs: nothing from the files before it.

   License: see pffft_priv_impl.hpp. */

/* define own constants required to turn off g++ extensions .. */
#ifndef M_PI
#  define M_PI 3.14159265358979323846 /* pi */
#endif

#ifndef M_SQRT2
#  define M_SQRT2 1.41421356237309504880 /* sqrt(2) */
#endif

#ifndef M_SQRT1_2
#  define M_SQRT1_2 0.707106781186547524400844362104849039 /* 1/sqrt(2) */
#endif

/* The functions of the API that take no setup. They answer for the four lanes
   (or the one lane) that take every transform, not for the eight. */
extern "C" int FUNC_SIMD_SIZE(void) { return PF_OPS::lanes; }

extern "C" int FUNC_MIN_FFT_SIZE(pffft_transform_t transform)
{
  /* unfortunately, the fft size must be a multiple of 16 for complex FFTs
     and 32 for real FFTs -- a lot of stuff would need to be rewritten to
     handle other cases (or maybe just switch to a scalar fft, I don't know..) */
  int simdSz = FUNC_SIMD_SIZE();
  if (transform == PFFFT_REAL) return (2 * simdSz * simdSz);
  else if (transform == PFFFT_COMPLEX) return (simdSz * simdSz);
  else return 1;
}

extern "C" int FUNC_IS_VALID_SIZE(int N, pffft_transform_t cplx)
{
  const int N_min = FUNC_MIN_FFT_SIZE(cplx);
  int       R     = N;
  while (R >= 5 * N_min && (R % 5) == 0) R /= 5;
  while (R >= 3 * N_min && (R % 3) == 0) R /= 3;
  while (R >= 2 * N_min && (R % 2) == 0) R /= 2;
  return (R == N_min) ? 1 : 0;
}

extern "C" int FUNC_NEAREST_SIZE(int N, pffft_transform_t cplx, int higher)
{
  int       d;
  const int N_min = FUNC_MIN_FFT_SIZE(cplx);
  if (N < N_min) N = N_min;
  d = (higher) ? N_min : -N_min;
  if (d > 0) N = N_min * ((N + N_min - 1) / N_min); /* round up */
  else N = N_min * (N / N_min);                     /* round down */

  for (;; N += d)
    if (FUNC_IS_VALID_SIZE(N, cplx)) return N;
}

extern "C" const char* FUNC_SIMD_ARCH(void) { return VARCH; }
