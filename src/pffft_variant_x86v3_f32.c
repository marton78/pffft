/* The x86-64-v3 variant of pffft.c in a build that dispatches at run time
   (pffft_dispatch.h): the same SSE kernels, compiled with VEX and FMA
   (-march=x86-64-v3, /arch:AVX2: CMake sets them for this file). In other
   builds the file is empty. */
#if defined(PFFFT_DISPATCH) && defined(PFFFT_VARIANT_X86V3)
#  if !defined(__AVX2__)
#    error "src/pffft_variant_x86v3_f32.c needs the flags of x86-64-v3 (-march=x86-64-v3, /arch:AVX2)"
#  endif
#  define PFFFT_VARIANT_PREFIX pffft_sse1_fma_
#  define PFFFT_VARIANT_NAME "SSE1+FMA"
#  define PFFFT_VARIANT_TABLE pffft_variant_x86v3
#  include "pffft.c"
#else
typedef int pffft_variant_x86v3_f32_empty; /* a translation unit needs a declaration */
#endif
