/* The SIMD variants built in (pffft_variant_name()): their names, the
   default one (pffft_default_variant(), pffft_simd_arch() its backend,
   pffft_default_tuning(), new_setup()), the
   ones this CPU runs (each runs as forced), and that they compute the same
   ordered spectra: an ordered spectrum of one variant transforms back with
   any other, and the spectra agree to rounding. Unordered spectra may have
   another layout in each variant (pffft_transform()); test_pffft checks
   them within each.

     test_simd_variants [--expect-count=N] [--expect-count-f32=N] [--expect-count-f64=N]
                        [--expect-default-f32=NAME] [--expect-default-f64=NAME]

   The options fail the test unless each precision (or the one named) has N
   variants, or this CPU gets the variant NAME: CI's emulated CPUs check the
   choice with them. */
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

/* the N of --expect-count...=N: a positive number, anything else would
   turn the check off; 0 if bad */
static int expect_count(const char *arg) {
  char *end;
  long n = strtol(arg, &end, 10);
  if (end == arg || *end || n <= 0 || n > 100) return 0;
  return (int)n;
}

int main(int argc, char **argv) {
  int i, count32 = 0, count64 = 0, failed = 0;
  const char *def32 = NULL, *def64 = NULL;
  for (i = 1; i < argc; i++) {
    if (!strncmp(argv[i], "--expect-count", 14)) {
      const char *a = argv[i] + 14;
      int n, *which[2] = {&count32, &count64}, w0 = 0, w1 = 2;
      if (!strncmp(a, "-f32=", 5)) a += 5, w1 = 1;
      else if (!strncmp(a, "-f64=", 5)) a += 5, w0 = 1;
      else if (*a == '=') a += 1;
      else a = "";
      n = expect_count(a);
      if (!n) {
        fprintf(stderr, "bad option %s\n", argv[i]);
        return 1;
      }
      for (; w0 < w1; w0++) *which[w0] = n;
    } else if (!strncmp(argv[i], "--expect-default-f32=", 21)) def32 = argv[i] + 21;
    else if (!strncmp(argv[i], "--expect-default-f64=", 21)) def64 = argv[i] + 21;
    else {
      fprintf(stderr, "unknown option %s\n", argv[i]);
      return 1;
    }
  }
#ifdef PFFFT_ENABLE_FLOAT
  failed += check_f32("f32", count32, def32);
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  failed += check_f64("f64", count64, def64);
#endif
  (void)def32, (void)def64, (void)count32, (void)count64;
  printf("%s\n", failed ? "FAILED" : "all checks passed");
  return failed ? 1 : 0;
}
