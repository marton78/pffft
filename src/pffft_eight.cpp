/* The eight-lane copy of pffft.cpp (pffft_precision_impl.h): with
   PFFFT_EIGHT_LANES, the same code with eight floats per vector
   (simd/pf_avx_float.h: AVX2 and FMA on x86-64), for the complex transforms
   that the four-lane copy of pffft.cpp hands it. Compiled with the same flags
   as pffft.cpp; empty where they do not target AVX2 and FMA. */
#define PFFFT_EIGHT_LANES 1
#include "pffft.cpp"
