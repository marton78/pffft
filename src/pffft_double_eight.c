/* The eight-lane copy of pffft_double.c (pffft_precision_impl.h): with
   PFFFT_EIGHT_LANES, the same code with eight doubles per vector
   (simd/pf_avx512_double.h: AVX-512 on x86-64), for the complex transforms
   that the four-lane copy of pffft_double.c hands it. Compiled with the same
   flags as pffft_double.c; empty where they do not target AVX-512. */
#define PFFFT_EIGHT_LANES 1
#include "pffft_double.c"
