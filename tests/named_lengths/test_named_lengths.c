/* Tests a library that was built for named lengths (PFFFT_LENGTHS, docs/tuning.md).

     test_named_lengths real:256,1024 complex:512

   The arguments are the lengths, as in PFFFT_LENGTHS. The test checks:
   - Which lengths the library has: pffft_is_valid_size(), pffft_nearest_transform_size() and
     pffft_new_setup() for named and for other lengths.
   - Thresholds of the caller that ask for code which the library lacks: the results are the
     same up to rounding. test_accuracy compares the results with an exact transform.
   - pffastconv: a setup exists if and only if the library has the transform for it, and the
     convolution is right.

     test_named_lengths --bits real:256,1024 complex:512

   prints a hash of the result of each function for each length, in each SIMD variant that this CPU
   runs. A library for all lengths can do this too. check_named_lengths.cmake compares both. */
#include "pffft/pffft.h"
#include "pffft/pffft_double.h"
#ifdef PFFFT_ENABLE_FLOAT
#  include "pffft/pffastconv.h"
#endif

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_NAMED 64
#define LONGEST (1 << 26) /* the longest transform of pffft */

/* The named lengths of the real transforms, [0], and of the complex ones, [1]. */
static int named[2][MAX_NAMED];
static int num_named[2];

static const char *const kind_names[2] = {"real", "complex"};
static const pffft_transform_t kinds[2] = {PFFFT_REAL, PFFFT_COMPLEX};

/* Reads an argument such as real:256,1024. Returns 0 if it is none. */
static int read_lengths(const char *arg) {
  const int cplx = strncmp(arg, "complex:", 8) == 0;
  if (!cplx && strncmp(arg, "real:", 5) != 0) return 0;
  do {
    arg = strpbrk(arg, ":,") + 1;
    if (num_named[cplx] == MAX_NAMED) return 0;
    named[cplx][num_named[cplx]++] = atoi(arg);
  } while (strchr(arg, ','));
  return 1;
}

static int is_named(int n, int cplx) {
  for (int i = 0; i < num_named[cplx]; ++i)
    if (named[cplx][i] == n) return 1;
  return 0;
}

/* The next named length from n upwards, or 0. Downwards, the smallest one if all are above n. */
static int nearest_named(int n, int cplx, int higher) {
  int best = 0, smallest = 0;
  for (int i = 0; i < num_named[cplx]; ++i) {
    const int m = named[cplx][i];
    if ((higher ? m >= n : m <= n) && (!best || (higher ? m < best : m > best))) best = m;
    if (!smallest || m < smallest) smallest = m;
  }
  return best || higher ? best : smallest;
}

/* Thresholds of a caller. Most of them ask for code that a library for few lengths lacks. */
typedef struct tuning_change {
  const char *name;
  size_t split;       /* split_max_real and split_max_complex */
  size_t large;       /* prefetch_min_* and whole_lines_min_* */
  size_t radix6_max;
  size_t eight_lanes; /* eight_lanes_max_complex */
  size_t radix8;      /* split_radix8_min_complex */
  size_t sweeps;      /* split_level_sweeps_min_* */
} tuning_change;

static const tuning_change changes[] = {
  {"four lanes, no radix 6", SIZE_MAX, SIZE_MAX,        0,        0, SIZE_MAX, SIZE_MAX},
  {"radix 6 everywhere",     SIZE_MAX,        0, SIZE_MAX, SIZE_MAX, SIZE_MAX, SIZE_MAX},
  {"split at 256 B",              256,        0, SIZE_MAX, SIZE_MAX, SIZE_MAX,        0},
  {"split at 2 KiB, radix 8",    2048,        0,        0, SIZE_MAX,        0, SIZE_MAX},
  {"split at 2 KiB, four lanes", 2048, SIZE_MAX,        0,        0,        0,        0},
};
#define NCHANGES ((int)(sizeof changes / sizeof changes[0]))

static void change_tuning(pffft_tuning_t *t, const tuning_change *c) {
  t->split_max_real = t->split_max_complex = c->split;
  t->prefetch_min_real = t->prefetch_min_complex = c->large;
  t->whole_lines_min_real = t->whole_lines_min_complex = c->large;
  t->radix6_max = c->radix6_max;
  t->eight_lanes_max_complex = c->eight_lanes;
  t->split_radix8_min_complex = c->radix8;
  t->split_level_sweeps_min_real = t->split_level_sweeps_min_complex = c->sweeps;
}

static void *allocate(size_t bytes) {
  void *p = pffft_aligned_malloc(bytes);
  if (!p) {
    printf("out of memory\n");
    exit(1);
  }
  memset(p, 0, bytes);
  return p;
}

static uint64_t hash(const void *data, size_t bytes) {
  const unsigned char *p = (const unsigned char *)data;
  uint64_t h = 1469598103934665603u;
  for (size_t i = 0; i < bytes; ++i) h = (h ^ p[i]) * 1099511628211u;
  return h;
}

/* pseudo-random numbers between -1 and 1, the same in each run */
static double next_random(void) {
  static uint32_t state = 1;
  state = state * 1664525u + 1013904223u;
  return (double)(state >> 8) / (1 << 23) - 1;
}

#ifdef PFFFT_ENABLE_FLOAT
#  define NL(name) pffft_##name
#  define NL_SETUP PFFFT_Setup
#  define NL_SCALAR float
#  define NL_PRECISION "float"
#  define NL_TOLERANCE 1e-6
#  include "test_named_lengths_impl.h"
#  undef NL
#  undef NL_SETUP
#  undef NL_SCALAR
#  undef NL_PRECISION
#  undef NL_TOLERANCE
#endif
#ifdef PFFFT_ENABLE_DOUBLE
#  define NL(name) pffftd_##name
#  define NL_SETUP PFFFTD_Setup
#  define NL_SCALAR double
#  define NL_PRECISION "double"
#  define NL_TOLERANCE 1e-15
#  include "test_named_lengths_impl.h"
#endif

#ifdef PFFFT_ENABLE_FLOAT
/* One kind of data with one length of the blocks. Returns the number of failures. */
static int check_convolution(int block, int flags, int *setups) {
  enum { FILTER = 9 };
  const int step = flags & PFFASTCONV_CPLX_INP_OUT ? 2 : 1;
  const int inputs = 3 * block, outputs = inputs - FILTER + 1;
  /* complex data needs a real transform of twice the length with PFFASTCONV_CPLX_SINGLE_FFT */
  const int length = flags & PFFASTCONV_CPLX_SINGLE_FFT ? 2 * block : block;
  float filter[FILTER], *x, *y;
  int got = block, n, failed = 0;
  PFFASTCONV_Setup *s;
  for (int k = 0; k < FILTER; ++k) filter[k] = (float)next_random();
  s = pffastconv_new_setup(filter, FILTER, &got, flags);
  if (got != block || !s != !is_named(length, 0)) {
    printf("pffastconv, blocks of %d, flags %d: %s setup, blocks of %d\n", block, flags,
           s ? "a" : "no", got);
    ++failed;
  }
  if (!s) return failed;
  ++*setups;
  x = (float *)allocate(sizeof(float) * (size_t)(step * inputs));
  y = (float *)allocate(sizeof(float) * (size_t)(step * inputs));
  for (int i = 0; i < step * inputs; ++i) x[i] = (float)next_random();
  n = pffastconv_apply(s, x, inputs, y, 1);
  if (n != outputs) {
    printf("pffastconv, blocks of %d, flags %d: %d samples\n", block, flags, n);
    ++failed;
  }
  for (int i = 0; i < step * n; ++i) {
    double sum = 0;
    for (int k = 0; k < FILTER; ++k) sum += (double)filter[FILTER - 1 - k] * x[i + step * k];
    if (!(fabs(sum - y[i]) < 1e-4)) {
      printf("pffastconv, blocks of %d, flags %d: wrong sample %d\n", block, flags, i);
      ++failed;
      break;
    }
  }
  pffft_aligned_free(x);
  pffft_aligned_free(y);
  pffastconv_destroy_setup(s);
  return failed;
}

/* Blocks of all lengths that pffastconv can have with its short filter here. */
static int check_convolutions(void) {
  const int smallest = 2 * pffft_simd_size() * pffft_simd_size();
  int failed = 0, setups = 0;
  for (int block = smallest < 16 ? 16 : smallest; block <= 1 << 20; block *= 2) {
    failed += check_convolution(block, 0, &setups);
    failed += check_convolution(block, PFFASTCONV_CPLX_INP_OUT, &setups);
    failed += check_convolution(block, PFFASTCONV_CPLX_INP_OUT | PFFASTCONV_CPLX_SINGLE_FFT, &setups);
  }
  printf("pffastconv: %d setups\n", setups);
  return failed;
}
#endif

int main(int argc, char **argv) {
  const int bits = argc > 1 && strcmp(argv[1], "--bits") == 0;
  int failed = 0;
  for (int i = 1 + bits; i < argc; ++i) {
    if (read_lengths(argv[i])) continue;
    printf("not a list of lengths: %s\n", argv[i]);
    return 1;
  }
  if (num_named[0] + num_named[1] == 0) {
    printf("usage: test_named_lengths [--bits] real:256,1024 complex:512\n");
    return 1;
  }
#ifdef PFFFT_ENABLE_FLOAT
  failed += bits ? pffft_print_bits() : pffft_check_named_lengths();
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  failed += bits ? pffftd_print_bits() : pffftd_check_named_lengths();
#endif
#ifdef PFFFT_ENABLE_FLOAT
  if (!bits) failed += check_convolutions();
#endif
  printf("%s\n", failed ? "FAILED" : "all checks passed");
  return failed ? 1 : 0;
}
