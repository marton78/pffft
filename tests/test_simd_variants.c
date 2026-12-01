/* The SIMD variants built in (pffft_variant_name()): their names, the
   default one (pffft_default_variant(), pffft_simd_arch() its backend,
   pffft_default_tuning(), new_setup()), the
   ones this CPU runs (each runs as forced), and that they compute the same
   layout: a spectrum of one variant transforms back with any other, and the
   spectra agree to rounding.

     test_simd_variants [--expect-count=N] [--expect-default-f32=NAME]
                        [--expect-default-f64=NAME]

   The options fail the test unless each precision has N variants, or this
   CPU gets the variant NAME: CI's emulated CPUs check the choice with them. */
#include "pffft/pffft.h"
#include "pffft/pffft_double.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef PFFFT_ENABLE_FLOAT
#  define SV(name) pffft_##name
#  define SV_FN check_f32
#  define SV_SETUP PFFFT_Setup
#  define SV_SCALAR float
#  include "test_simd_variants_impl.h"
#  undef SV
#  undef SV_FN
#  undef SV_SETUP
#  undef SV_SCALAR
#endif
#ifdef PFFFT_ENABLE_DOUBLE
#  define SV(name) pffftd_##name
#  define SV_FN check_f64
#  define SV_SETUP PFFFTD_Setup
#  define SV_SCALAR double
#  include "test_simd_variants_impl.h"
#endif

int main(int argc, char **argv) {
  int i, count = 0, failed = 0;
  const char *def32 = NULL, *def64 = NULL;
  for (i = 1; i < argc; i++) {
    if (!strncmp(argv[i], "--expect-count=", 15)) {
      /* a positive number: anything else would turn the check off */
      char *end;
      long n = strtol(argv[i] + 15, &end, 10);
      if (end == argv[i] + 15 || *end || n <= 0 || n > 100) {
        fprintf(stderr, "bad option %s\n", argv[i]);
        return 1;
      }
      count = (int)n;
    } else if (!strncmp(argv[i], "--expect-default-f32=", 21)) def32 = argv[i] + 21;
    else if (!strncmp(argv[i], "--expect-default-f64=", 21)) def64 = argv[i] + 21;
    else {
      fprintf(stderr, "unknown option %s\n", argv[i]);
      return 1;
    }
  }
#ifdef PFFFT_ENABLE_FLOAT
  failed += check_f32("f32", count, def32);
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  failed += check_f64("f64", count, def64);
#endif
  (void)def32, (void)def64;
  printf("%s\n", failed ? "FAILED" : "all checks passed");
  return failed ? 1 : 0;
}
