/* Tests that the functions for single short lengths (src/fft/short_transform.hpp) give the same
   bits as the general code.

   A setup whose tuning asks for prefetches and whole-line stores in all arrays runs the general
   code. These two change no bits, so the test compares the default setup with this one: every valid
   length up to MAX_LENGTH, in every SIMD variant that this CPU runs, both directions, ordered and
   not, in place and out of place, with and without a work array. The arrays are aligned to 16 bytes
   for float and to 32 for double, not to more (test_pffft_align16 has smaller alignments). The
   transforms out of place must not change their input.

   The test also prints the lengths with functions of their own: these do not write to the work
   array, the general code does. If a variant that must have some has none, the test fails. */
#include "pffft/pffft.h"
#include "pffft/pffft_double.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_LENGTH 512

/* whether this variant must have functions (src/fft/short_lengths.hpp) */
static int expect_functions(const char *variant) {
#if defined(PFFFT_DISABLE_SHORT_TRANSFORMS)
  (void)variant;
  return 0;
#else
  return strstr(variant, "x86_64_v3") || strstr(variant, "x86_64_v4") || strstr(variant, "rv64_v")
#  if defined(__aarch64__)
         || strstr(variant, "NEON")
#  endif
      ;
#endif
}

#ifdef PFFFT_ENABLE_FLOAT
#  define SH(name) pffft_##name
#  define SH_SETUP PFFFT_Setup
#  define SH_SCALAR float
#  define SH_ALIGN 16
#  include "test_short_transforms_impl.h"
#  undef SH
#  undef SH_SETUP
#  undef SH_SCALAR
#  undef SH_ALIGN
#endif
#ifdef PFFFT_ENABLE_DOUBLE
#  define SH(name) pffftd_##name
#  define SH_SETUP PFFFTD_Setup
#  define SH_SCALAR double
#  define SH_ALIGN 32
#  include "test_short_transforms_impl.h"
#endif

int main(void) {
  int failed = 0;
#ifdef PFFFT_ENABLE_FLOAT
  failed += pffft_check_short("float");
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  failed += pffftd_check_short("double");
#endif
  printf("%s\n", failed ? "FAILED" : "all checks passed");
  return failed ? 1 : 0;
}
