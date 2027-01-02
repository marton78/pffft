// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief Which kernels this copy of pffft can leave out, because no row of the table of thresholds
chooses them here.

The table in `pffft_tuning.h` has a row of thresholds for each CPU. The thresholds choose the
kernels of a pass (`passes/pass_policy.hpp`). Some kernels are useful only on a few CPUs, and some
of them never run in a certain copy. The library leaves out these kernels:

1. **Whole lines in a copy without AVX2.** In the rows for x86, only CPUs with AVX2 store whole
   lines. So in a library with runtime dispatch, a copy for older CPUs has no kernels for whole
   lines: see `whole_lines_chosen`. If your own list of variants has no copy with AVX2 for a
   precision, this precision has no whole lines.
2. **Some kernels of radix 4 with four lanes, if the copy has eight lanes too**
   (`Layout::beside_eight`). Complex transforms then have eight lanes if their length is a multiple
   of 64, and real ones of up to `split_max_real` bytes if it is a multiple of 128. So these kernels
   never run:
   - Two rows per register (`Layout::has_wide_rows`). Such a pass needs an even number of blocks,
     and real ones also rows with an even number of vectors. The transforms that stay with four
     lanes have no such pass, except long real ones. But those are split, and their blocks are
     larger than `wide_rows_max_real`.
   - Complex passes with whole lines and prefetches (`with_line_flags()` in
     `passes/pass_policy.hpp`). The complex transforms that stay with four lanes have radix 4 only
     in the last two passes. These get at most a leaf block of `split_max_complex` bytes, and the
     rows with whole lines prefetch only larger arrays.
   - Whole lines in the first pass of a complex transform, if it is fused with the step before it
     (`SplitTop::split_top()` in `split_top.hpp`). Of the complex transforms that stay with four
     lanes, only the one of 96 points has such a pass of radix 4. It is too short for whole lines.

   The table switches eight lanes off on some CPUs. Their rows have neither two rows per register
   nor whole lines in complex transforms.
3. **Real passes of radix 4 with whole lines, but without prefetches** (`with_line_flags()`). In the
   rows with whole lines, real transforms prefetch whenever they store whole lines.

A program can set its own thresholds (`pffft_new_setup_tuned()`). If they ask for a kernel that the
copy does not have, another kernel runs and gives the same bits.

With the switch `PFFFT_ALL_KERNELS`, the library has all kernels (`all_kernels` in
`pffft_config.h`). `benchmarks/tune.py` needs that to find the thresholds of a CPU.

The rules follow from the rows of the table. `tests/test_tuning_table.c` checks that the rows fit
rules 2 and 3.
*/

#ifndef PFFFT_FFT_CHOSEN_KERNELS_HPP
#define PFFFT_FFT_CHOSEN_KERNELS_HPP

#include "../pffft_config.h"  // IWYU pragma: keep (all_kernels)

#ifdef PFFFT_DISPATCH
#  define PF_CPU_FEATURES_NO_DETECT  // the bits only: pffft_common.c detects
#  include "../cpu_features/pf_cpu_features.h"
#endif

namespace {

#if defined(PFFFT_DISPATCH) && defined(PF_X86_AVX2)
/// Whether a CPU whose row in `pffft_tuning.h` has whole lines can run this copy.
constexpr bool whole_lines_chosen = all_kernels || (PF_CPU_COMPILED & PF_X86_AVX2) != 0;
#else
/// In a build with one SIMD variant, and on other architectures, the answer is always yes.
constexpr bool whole_lines_chosen = true;
#endif

}  // namespace

#endif  // PFFFT_FFT_CHOSEN_KERNELS_HPP
