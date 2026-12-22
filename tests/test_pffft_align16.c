/* Buffers aligned to 16 bytes, not 32: every entry point, with input,
   output and work at 16 bytes past a 64-byte boundary, and with work NULL
   (the scratch on the stack), against the same calls on buffers aligned to
   64, bit for bit, in every SIMD variant this CPU runs. float takes them
   in every variant (its contract is 16 bytes); double in the variants that
   take them too, SSE2 and every variant above the baseline of a build that
   dispatches at run time (an AVX build with TARGET_C_ARCH, or an AVX
   baseline, needs 32, as the header says). The default tuning and one that splits the transforms at
   1 KiB. On 32-bit Arm, float also at 8 bytes past it: its NEON and Helium
   vectors are aligned to 8 bytes, and GCC and Clang load and store NEON's
   with instructions that fault on less (vld1.64 with an alignment hint).
   Real hardware or qemu: Rosetta does not fault on misalignment.
   Skipped (77) in builds with assertions, which check 32 bytes for double. */
#include "pffft/pffft.h"
#include "pffft/pffft_double.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NOPS 11

#ifdef NDEBUG
#  ifdef PFFFT_ENABLE_FLOAT
#    define AL(name) pffft_##name
#    define AL_FN check_f32
#    define AL_SETUP PFFFT_Setup
#    define AL_SCALAR float
#    include "test_pffft_align16_impl.h"
#    undef AL
#    undef AL_FN
#    undef AL_SETUP
#    undef AL_SCALAR
#  endif
#  ifdef PFFFT_ENABLE_DOUBLE
#    define AL(name) pffftd_##name
#    define AL_FN check_f64
#    define AL_SETUP PFFFTD_Setup
#    define AL_SCALAR double
#    include "test_pffft_align16_impl.h"
#  endif
#endif

int main(void) {
  setvbuf(stdout, NULL, _IONBF, 0); /* what ran before a fault */
#ifndef NDEBUG
  printf("a build with assertions (they check 32 bytes for double): skipped\n");
  return 77;
#else
  int tested = 0, failed = 0;
#  ifdef PFFFT_ENABLE_FLOAT
  failed += check_f32("f32", 1, &tested);
#  endif
#  ifdef PFFFT_ENABLE_DOUBLE
  failed += check_f64("f64", 0, &tested);
#  endif
  if (!failed && !tested) {
    printf("no variant here takes buffers aligned to 16 bytes: skipped\n");
    return 77;
  }
  printf("%s\n", failed ? "FAILED" : "all checks passed");
  return failed ? 1 : 0;
#endif
}
