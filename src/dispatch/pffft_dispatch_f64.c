/* The public functions for double that deal with the SIMD variants
   (pffft_dispatch_impl.h). pffft_dispatch_f32.c has those for float, and says more. */

#include "pffft_double.h"

#define PD_PREFIX pffftd_
#define PD_SETUP PFFFTD_Setup
#define PD_SCALAR double
#ifdef PFFFT_F64_VARIANT_1
#  define PD_VARIANT_1 PFFFT_F64_VARIANT_1
#endif
#ifdef PFFFT_F64_VARIANT_2
#  define PD_VARIANT_2 PFFFT_F64_VARIANT_2
#endif
#ifdef PFFFT_F64_VARIANT_3
#  define PD_VARIANT_3 PFFFT_F64_VARIANT_3
#endif
#ifdef PFFFT_F64_VARIANT_4
#  define PD_VARIANT_4 PFFFT_F64_VARIANT_4
#endif

#include "pffft_dispatch_impl.h"
