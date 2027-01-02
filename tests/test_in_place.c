/* Tests that a transform in place gives the same bits as out of place, and that it does so
   with a work array and without one (work NULL).

   A transform in place takes other steps than one out of place, and which ones depends on the number
   of passes, on the direction, on the order of the spectrum and on whether the transform is split.
   So the test takes every valid length up to MAX_LENGTH, which gives plans with one to seven
   passes and with all radices. It takes each length in every SIMD variant that this CPU runs, and
   with the tunings in the list below: with four and with eight lanes, not split and split over one
   or more levels, composed and with a sweep per level, with and without the kernels for large
   arrays, with and without radix 8 at the beginning of a split. test_accuracy tests that the
   results are right. */
#include "pffft/pffft.h"
#include "pffft/pffft_double.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_LENGTH 3072

/* The changes of the default tuning. split: split_max_real and split_max_complex, 0: no change.
   level_sweeps: both split_level_sweeps_min_ fields. large: the thresholds of the kernels for large
   arrays are 0, so that all arrays count as large. four_lanes: no transform has eight lanes.
   radix8: split complex transforms begin with radix 8 where they can, otherwise none does. */
typedef struct tuning_change {
  const char *name;
  size_t split;
  size_t level_sweeps;
  int large;
  int four_lanes;
  int radix8;
} tuning_change;

static const tuning_change changes[] = {
  {"default",                               0,        0, 0, 0, 0},
  {"large",                                 0,        0, 1, 0, 0},
  {"four lanes",                            0,        0, 0, 1, 0},
  {"four lanes, large",                     0,        0, 1, 1, 0},
  {"split at 2 KiB, composed",           2048, SIZE_MAX, 0, 1, 0},
  {"split at 2 KiB, a sweep per level",  2048,        0, 0, 1, 0},
  {"split at 256 B, composed, large",     256, SIZE_MAX, 1, 1, 0},
  {"split at 256 B, a sweep per level",   256,        0, 0, 1, 0},
  {"split at 2 KiB, eight lanes, composed, large",     2048, SIZE_MAX, 1, 0, 0},
  {"split at 256 B, eight lanes, a sweep per level",    256,        0, 0, 0, 0},
  {"split at 2 KiB, radix 8, composed, large",         2048, SIZE_MAX, 1, 0, 1},
  {"split at 2 KiB, radix 8, a sweep per level",       2048,        0, 0, 0, 1},
  {"split at 256 B, radix 8, composed",                 256, SIZE_MAX, 0, 0, 1},
  {"split at 256 B, radix 8, a sweep per level, large", 256,        0, 1, 0, 1},
};
#define NCHANGES ((int)(sizeof changes / sizeof changes[0]))

static void change_tuning(pffft_tuning_t *t, const tuning_change *c, int variant) {
  t->variant = variant;
  if (c->split) {
    t->split_max_real = t->split_max_complex = c->split;
    t->split_level_sweeps_min_real = t->split_level_sweeps_min_complex = c->level_sweeps;
  }
  if (c->large) {
    t->prefetch_min_real = t->prefetch_min_complex = 0;
    t->whole_lines_min_real = t->whole_lines_min_complex = 0;
  }
  if (c->four_lanes) t->eight_lanes_max_complex = 0;
  t->split_radix8_min_complex = c->radix8 ? 0 : SIZE_MAX;
}

#ifdef PFFFT_ENABLE_FLOAT
#  define IP(name) pffft_##name
#  define IP_SETUP PFFFT_Setup
#  define IP_SCALAR float
#  include "test_in_place_impl.h"
#  undef IP
#  undef IP_SETUP
#  undef IP_SCALAR
#endif
#ifdef PFFFT_ENABLE_DOUBLE
#  define IP(name) pffftd_##name
#  define IP_SETUP PFFFTD_Setup
#  define IP_SCALAR double
#  include "test_in_place_impl.h"
#endif

int main(void) {
  int failed = 0;
#ifdef PFFFT_ENABLE_FLOAT
  failed += pffft_check_in_place("float");
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  failed += pffftd_check_in_place("double");
#endif
  printf("%s\n", failed ? "FAILED" : "all checks passed");
  return failed ? 1 : 0;
}
