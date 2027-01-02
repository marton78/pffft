// Tests the limits by which a library for named lengths (PFFFT_LENGTHS) leaves out code. They
// repeat values of the table in src/pffft_tuning.h and must fit each of its rows.
#define PFFFT_REAL_LENGTHS 32  // small_array_length exists only in a library for named lengths
#include "fft/named_lengths.hpp"
#include "pffft_tuning.h"

#include <cstdio>

int main()
{
  // The arrays that count as small have this number of bytes. The constant is for float here.
  const size_t small = small_array_length * sizeof(float);

  int failed = 0;
  for (const tuning_row& row : tuning_rows) {
    const auto check = [&](const char* limit, bool fits) {
      if (fits) return;
      printf("%s: %s does not fit this row\n", row.name, limit);
      ++failed;
    };
    check("named_radix6_max", row.radix6_max.level == 0 && row.radix6_max.bytes == named_radix6_max);
    check("named_split_max",
          row.split_max_real.level == 0 && row.split_max_real.bytes >= named_split_max &&
              row.split_max_complex.level == 0 && row.split_max_complex.bytes >= named_split_max);
    check("small_array_length",
          row.whole_lines_min_real.bytes >= small && row.whole_lines_min_complex.bytes >= small);
  }
  if (!failed) printf("the limits fit all rows\n");
  return failed != 0;
}
