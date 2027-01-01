/* test_accuracy: this build's pffft against an exact FFT, and the
 * equivalences that must hold bit for bit within it (benchmarks/accuracy.c),
 * on short lengths of every kind of pass. A test program of its own rather
 * than bench_fft --accuracy, so that it runs wherever the tests do, without
 * the benchmarks: in CI on every SIMD backend, emulators included, also
 * with --split (test_accuracy_split) and with --radix8
 * (test_accuracy_split_radix8). Exits 1 if a check fails.
 *
 *   test_accuracy [--split | --radix8] [--variant=K] [N ...]    (default: the lengths below)
 *
 * --split: every setup splits arrays of more than 1 KiB into blocks
 * (pffft_new_setup_tuned()), so that the split transforms run at every
 * length, as deep as they go. None of them begins with radix 8, on any CPU:
 * the results must not depend on the CPU.
 * --radix8: the same, but complex transforms begin with radix 8 where they can
 * (split_radix8_min_complex: x86-64 with AVX2 and FMA).
 * --variant=K: every setup runs the K-th SIMD variant built in. A precision
 * that has fewer variants (on 32-bit Arm, double has one), or whose variant K
 * this CPU cannot run, is not tested then. Exits 77 (skipped) if that leaves
 * none.
 */
#include "bench.h"
#ifdef BENCH_HAVE_F32
#  include "pffft/pffft.h"
#endif
#ifdef BENCH_HAVE_F64
#  include "pffft/pffft_double.h"
#endif

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* what accuracy.c takes from platform.c in bench_fft */
void *bench_aligned_alloc(size_t bytes) {
  unsigned char *raw = (unsigned char *)malloc(bytes + 64 + sizeof(void *)), *p;
  if (!raw) return NULL;
  p = raw + sizeof(void *);
  p += (64 - (uintptr_t)p % 64) % 64;
  ((void **)p)[-1] = raw;
  return p;
}

void bench_aligned_free(void *p) {
  if (p) free(((void **)p)[-1]);
}

void *bench_dl_sym(void *lib, const char *symbol) {
  (void)lib;
  (void)symbol;
  return NULL;
}

int main(int argc, char **argv) {
  /* powers of two, and lengths with radix 3, 5 and 6 passes and the
     twiddle-free radix-8 and radix-6 last passes; those that are not valid
     for the backend are skipped */
  static const int defaults[] = {16,  32,  48,  64,   96,   128,  160,  192,  256,  320,  384,
                                 480, 512, 640, 768, 1024, 1152, 1440, 2048, 2400, 3072, 3200, 4096};
  int sizes[64], nsizes = 0, prec[2] = {0, 0}, xform[2] = {1, 1}, failed;
  bench_tune tune; /* --split, --radix8 and --variant= */
  char err[256];
  bench_accuracy_lib lib = {"pffft", NULL, NULL};
#ifdef BENCH_HAVE_F32
  prec[0] = 1;
#endif
#ifdef BENCH_HAVE_F64
  prec[1] = 1;
#endif
  memset(&tune, 0, sizeof tune);
  for (int i = 1; i < argc && nsizes < 64; i++) {
    if (!strcmp(argv[i], "--split") || !strcmp(argv[i], "--radix8")) {
      tune.set |= BENCH_TUNE_SPLIT_REAL | BENCH_TUNE_SPLIT_COMPLEX | BENCH_TUNE_SPLIT_RADIX8;
      tune.tuning.split_radix8_min_complex = strcmp(argv[i], "--radix8") ? BENCH_TUNE_NEVER : 0;
      tune.tuning.split_max_real = tune.tuning.split_max_complex = 1024;
      lib.tune = &tune;
    } else if (!strncmp(argv[i], "--variant=", 10) && atoi(argv[i] + 10) >= 1) {
      tune.set |= BENCH_TUNE_VARIANT;
      tune.tuning.variant = atoi(argv[i] + 10);
      lib.tune = &tune;
    } else {
      sizes[nsizes++] = atoi(argv[i]);
    }
  }
  if (tune.set & BENCH_TUNE_VARIANT) { /* a precision without variant K */
    const int k = tune.tuning.variant;
    int has[2] = {0, 0};
#ifdef BENCH_HAVE_F32
    has[0] = pffft_variant_name(k) != NULL;
#endif
#ifdef BENCH_HAVE_F64
    has[1] = pffftd_variant_name(k) != NULL;
#endif
    for (int f64 = 0; f64 < 2; f64++)
      if (prec[f64] && !has[f64] && has[!f64]) {
        printf("%s: no variant %d: not tested\n", f64 ? "f64" : "f32", k);
        prec[f64] = 0;
      }
  }
  for (int f64 = 0; f64 < 2; f64++) {
    int r = prec[f64] ? bench_variant_check(NULL, f64, lib.tune, err, sizeof err) : 0;
    if (r) printf("%s: %s%s\n", f64 ? "f64" : "f32", err, r == -2 ? ": not tested" : "");
    if (r == -2) prec[f64] = 0;
    else if (r) return 1;
  }
  if (!prec[0] && !prec[1]) return 77;
  if (!nsizes)
    for (size_t i = 0; i < sizeof defaults / sizeof defaults[0]; i++) sizes[nsizes++] = defaults[i];
  bench_accuracy_columns(stdout);
  failed = bench_accuracy(stdout, &lib, 1, sizes, nsizes, prec, xform, 2, 1, 0);
  printf("%s\n", failed ? "FAILED" : "all checks passed");
  return failed ? 1 : 0;
}
