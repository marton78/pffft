/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* Checks that the x86 rows of src/pffft_tuning.h fit the rules by which pffft leaves out kernels
   (src/fft/chosen_kernels.hpp). If a row does not fit, pffft has no such kernel for the CPUs of the
   row. The transforms are still right, but slower than the row intends.

   If this test fails for a new row, change the rule in chosen_kernels.hpp, or the row. The test
   does not check rule 1, because the table does not say which CPUs have AVX2. If a CPU without AVX2
   gets whole lines, change that rule too.

   The test also finds a row that no CPU can get, because an earlier row matches all its CPUs.

   The rules concern only x86. A build for another architecture has no x86 rows, so CMake does not
   run this test there. */

#include "pffft_tuning.h"

#include <stdio.h>

#if PFFFT_CPU_BUILD == PFFFT_CPU_X86

/* A threshold in bytes. `cache` has the sizes of the L1 data cache, the L2 and the L3 cache, or 0
   if a size is unknown. */
static size_t bytes_of(const tuning_rule *r, const size_t *cache)
{
  if (r->level && cache[r->level - 1]) return cache[r->level - 1] / r->den * r->num;
  return r->bytes == NEVER_BYTES ? (size_t)-1 : r->bytes;
}

static int check(int ok, const tuning_row *row, const char *rule)
{
  if (!ok) printf("row \"%s\" (ids 0x%04x to 0x%04x): %s\n", row->name, row->id_min, row->id_max, rule);
  return !ok;
}

/* Whether the row `earlier` matches every CPU that `row` matches. */
static int hides(const tuning_row *earlier, const tuning_row *row)
{
  return (!earlier->vendor || earlier->vendor == row->vendor) && earlier->id_min <= row->id_min &&
         earlier->id_max >= row->id_max;
}

int main(void)
{
  static const size_t caches[][3] = {
    {0, 0, 0},
    {32 * KIB, 256 * KIB, 8 * MIB},
    {48 * KIB, 2 * MIB, 32 * MIB},
    {64 * KIB, 4 * MIB, 512 * MIB},
  };
  const size_t never = (size_t)-1;
  int failed = 0, rows = 0, with_lines = 0;
  size_t i, k;
  for (i = 0; i < sizeof tuning_rows / sizeof tuning_rows[0]; i++) {
    const tuning_row *row = &tuning_rows[i];
    if (row->arch != PFFFT_CPU_X86) continue;
    rows++;
    for (k = 0; k < i; k++)
      failed += check(!hides(&tuning_rows[k], row), row, "an earlier row matches all its CPUs");
    for (k = 0; k < sizeof caches / sizeof caches[0]; k++) {
#define BYTES_OF(field) bytes_of(&row->field, caches[k])
      const size_t lines_real = BYTES_OF(whole_lines_min_real), lines_complex = BYTES_OF(whole_lines_min_complex);
      const int lines = lines_real != never || lines_complex != never;
      const int wide_rows = BYTES_OF(wide_rows_min_real) <= BYTES_OF(wide_rows_max_real) ||
                            BYTES_OF(wide_rows_min_complex) <= BYTES_OF(wide_rows_max_complex);
      with_lines += lines && k == 0;
      /* Rule 2. A transform with four lanes must not be one that could have eight. A leaf block of
         a split transform is larger than a fifth of the limit, because the largest radix above it
         is 5 with four lanes. */
      failed += check(!wide_rows || (BYTES_OF(eight_lanes_max_complex) == never &&
                                     BYTES_OF(wide_rows_max_real) <= BYTES_OF(split_max_real) / 5),
                      row, "row kernels, but not eight lanes at every size");
      failed += check(lines_complex == never || (BYTES_OF(eight_lanes_max_complex) == never &&
                                                 BYTES_OF(prefetch_min_complex) > BYTES_OF(split_max_complex)),
                      row, "whole lines in complex transforms, but prefetches in leaf blocks, or not eight lanes at every size");
      /* rule 3 */
      failed += check(lines_real == never || BYTES_OF(prefetch_min_real) <= lines_real, row,
                      "real transforms with whole lines but without prefetches");
    }
  }
  printf("%d rows for x86, %d of them with whole lines: %d failures\n", rows, with_lines, failed);
  return failed || rows == 0;
}

#else

int main(void)
{
  printf("no rows for x86 in this build\n");
  return 1;
}

#endif
