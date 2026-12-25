/* Tests the transforms on buffers that are aligned to 16 bytes and to less.

   The test calls every entry point in every SIMD variant that this CPU runs.
   It uses the default tuning, a tuning that splits the transforms at 1 KiB, and
   one that runs the kernels that store whole cache lines. Input, output and
   work start 16 bytes past a 64-byte boundary, then 8 and 4 bytes past it, down
   to the smallest alignment that the variant takes. The test makes each call
   twice: with a work array, and with work NULL, which puts the scratch on the
   stack. The results must have the same bits as those of the same calls on
   buffers aligned to 64 bytes.

   The smallest alignment that a variant takes (smallest_align):
   - Scalar, one lane: the alignment of a scalar.
   - float, NEON on 64-bit Arm and WebAssembly SIMD: 4 bytes.
   - float, NEON on 64-bit Arm in a build with -mstrict-align: 16 bytes.
   - float, 32-bit Arm: 8 bytes, on Android 16. NEON and Helium vectors have
     this alignment there. GCC and Clang load and store the NEON vectors with
     vld1.64 and vst1.64 and an alignment hint. These instructions fault on
     less.
   - float, all others: 16 bytes.
   - double, SSE2, NEON and WebAssembly SIMD: 16 bytes.
   - double, variants above the baseline in a build that dispatches at run
     time: 16 bytes.
   - double, all others: 32 bytes, as the header says. An example is an AVX
     baseline (TARGET_C_ARCH). The test skips these variants.

   Limits of the test:
   - Rosetta does not fault on a misaligned access. Real hardware and qemu do.
   - On 64-bit Arm and WebAssembly no access faults. A build with
     -fsanitize=alignment reports there each access through a type that needs
     more alignment than the buffer has.
   - Builds with assertions skip the test (77), because the assertions check
     32 bytes for double. */
#include "pffft/pffft.h"
#include "pffft/pffft_double.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NOPS 11

/* The test passes work NULL only where the scratch has at most this size, because the scratch is
   then on the stack. The stack of Emscripten has 64 KB. */
#ifdef __EMSCRIPTEN__
#  define MAX_STACK_BYTES 32768
#else
#  define MAX_STACK_BYTES 262144
#endif

#ifdef NDEBUG
/* Returns the smallest alignment in bytes of the buffers that a variant takes. The test skips a
   variant that needs 32. k is the number of the variant; the baseline has number 1. */
static int smallest_align(const char *name, int k, int is_float) {
  if (strcmp(name, "Scalar") == 0) return is_float ? 4 : 8;
#if defined(__arm__) && !defined(__aarch64__)
#  ifdef __ANDROID__
  if (is_float) return 16;
#  else
  if (is_float) return 8;
#  endif
#endif
#if defined(__aarch64__) && !defined(__ARM_FEATURE_UNALIGNED) /* -mstrict-align */
  if (strcmp(name, "NEON") == 0) return 16;
#endif
  if (strcmp(name, "NEON") == 0 || strcmp(name, "WASM-SIMD") == 0) return is_float ? 4 : 16;
  /* k > 1: a build that dispatches gives the AVX vectors of double an alignment of 16 bytes */
  return is_float || k > 1 || strcmp(name, "SSE2") == 0 ? 16 : 32;
}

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
