/* The public functions for float that deal with the SIMD variants
   (pffft_dispatch_impl.h): almost all in a build that dispatches at run time,
   a few in any other. Both builds compile this file, with the compiler's own
   flags.
   pffft_dispatch_double.c has those for double. They are two sources, so that a
   program that links the static library and uses one precision gets no code of
   the other: an object that refers to both would bring all kernels of both into
   the program.
   validate_pffft_dispatch.c includes this file with PFFFT_VALIDATE_ONLY defined:
   it then has the public functions of the self-tests, and no others. */

#include "pffft.h"

#define PD_PREFIX pffft_
#define PD_SETUP PFFFT_Setup
#define PD_SCALAR float
#ifdef PFFFT_F32_VARIANT_1
#  define PD_VARIANT_1 PFFFT_F32_VARIANT_1
#endif
#ifdef PFFFT_F32_VARIANT_2
#  define PD_VARIANT_2 PFFFT_F32_VARIANT_2
#endif
#ifdef PFFFT_F32_VARIANT_3
#  define PD_VARIANT_3 PFFFT_F32_VARIANT_3
#endif
#ifdef PFFFT_F32_VARIANT_4
#  define PD_VARIANT_4 PFFFT_F32_VARIANT_4
#endif

#include "pffft_dispatch_impl.h"
