/* The x86-64-v3 variant of pffft_double.c in a build that dispatches at run
   time (pffft_dispatch.h): the AVX kernels with FMA (-march=x86-64-v3,
   /arch:AVX2: CMake sets them for this file), their vectors aligned to 16
   bytes (simd/pf_avx_double.h), so that they take the buffers the SSE2
   baseline takes. In other builds the file is empty. */
#if defined(PFFFT_DISPATCH) && defined(PFFFT_VARIANT_X86V3)
#  if !defined(__AVX2__)
#    error "src/pffft_variant_x86v3_f64.c needs the flags of x86-64-v3 (-march=x86-64-v3, /arch:AVX2)"
#  endif
#  define PFFFT_VARIANT_PREFIX pffftd_avx_fma_
#  define PFFFT_VARIANT_NAME "AVX+FMA"
#  define PFFFT_VARIANT_TABLE pffftd_variant_x86v3
#  define PFFFT_AVX_DOUBLE_UNALIGNED 1
#  include "pffft_double.c"
#else
typedef int pffft_variant_x86v3_f64_empty; /* a translation unit needs a declaration */
#endif
