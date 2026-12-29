// What the passes can do beyond their plain loops: the prefetches, the flags of a pass
// (PASS_PREFETCH, PASS_WHOLE_LINES, ...), their thresholds in a setup, and with_flags(), which
// finds the kernel for the flags of a pass.
//
// Contract: A flag chooses how a pass uses the memory and the registers. The result has the
// same bits with every flag, if the compiler contracts only within an expression
// (butterflies.hpp).
//
// License: see pffft_priv_impl.hpp.

#ifndef PFFFT_FFT_PASSES_PASS_POLICY_HPP
#define PFFFT_FFT_PASSES_PASS_POLICY_HPP

#include "../../pffft_config.h"
#include "../layout.hpp"

#include <cassert>
#include <cstddef>

// Prefetching the output of the passes, with a SIMD backend that has the function prefetch().
//
// Out of the L1 cache, the passes wait for their stores: each iteration writes to 2 to 8 output
// streams. So the passes prefetch each output stream PF_PREFETCH_DIST bytes ahead. docs/tuning.md
// has the measurements. The prefetch is one for reading, because one for writing is not faster.
//
// - Passes over arrays of less than the setup's prefetch_min_real or prefetch_min_complex bytes
//   (pffft_tuning_t) have no prefetches: in the L1 cache these only cost time. For the first pass
//   of a backward real transform, half of that is the limit (PASS_PREFETCH_IF_FIRST). The setup
//   decides which kernel a pass runs, f<PASS_PREFETCH> or f<0>. A test in each kernel would make
//   short transforms slower.
// - Not in the complex passes of radix 5 (see CplxPass<L, 5>).
// - Not in a build whose prefetch_output_code is false (pffft_config.h).
namespace {
// the distance in bytes: a constant, which the compiler folds into the
// instruction
constexpr int PF_PREFETCH_DIST = 128;

// Prefetches the line PF_PREFETCH_DIST bytes after (Dir = +1) or before (Dir = -1) each of the
// pointers. The passes call this function and prefetch_rows() if they have the flag PASS_PREFETCH:
//
//   if (F & PASS_PREFETCH) prefetch<L, +1>(y0, y2);
//
// The comment above says where that pays, and which passes and builds leave it out. A layout
// without prefetches never has the flag.
//
// Near the ends of a pass the address lies outside the array. A prefetch never faults there. C++
// does not allow computing such a pointer, so transform_with_work hides the arrays from the
// compiler (the comment there says how). An address computed with integers would be allowed
// everywhere. But Clang does not fold the offset into the instruction then, and each prefetch costs
// one instruction more.
//
// The test of the flag stands at the call, not in the function. The function would get its
// arguments without the flag too. They are not used then, but Clang makes other loops: some of
// radix 4 and 6 for 64-bit Arm get longer.
//
// The parameters are references because Clang rejects pointers by value (-Werror=align-mismatch):
// the deduced type P points to vectors with a larger alignment than Vec has in some backends. The
// function uses the addresses only, so the alignment does not matter.
template <class L, int Dir, class... P> ALWAYS_INLINE(void) prefetch([[maybe_unused]] const P&... p)
{
  if constexpr (L::prefetch)
    (L::Ops::prefetch(reinterpret_cast<const char*>(p) + Dir * PF_PREFETCH_DIST), ...);
}

// prefetch<L, +1>() for N rows at the same distance (in vectors) from each other: row0,
// row0 + distance, ... It is a recursion because Clang reloads some of the addresses from the stack
// if a loop computes them.
template <class L, int N>
ALWAYS_INLINE(void) prefetch_rows(const Vec_t<L>* row0, int distance)
{
  if constexpr (N > 1) prefetch_rows<L, N - 1>(row0, distance);
  prefetch<L, +1>(row0 + (N - 1) * distance);
}

// Prefetches the lines at the start of N rows for writing. The rows are as in prefetch_rows(). Only
// for L::has_wide.
template <class L, int N>
ALWAYS_INLINE(void) prefetch_rows_to_write(const Vec_t<L>* row0, int distance)
{
  if constexpr (N > 1) prefetch_rows_to_write<L, N - 1>(row0, distance);
  L::Wide::prefetchw(row0 + (N - 1) * distance);
}
}  // namespace

// The flags of the passes. Setup::pass_flags() computes them when a setup is made, from the size in
// bytes of the array that the pass gets and from the thresholds of the tuning (PassThresholds). It
// sets only flags for which the layout has kernels. All passes of a transform that is not split
// have the same flags, and so have all passes of a leaf block of a split one. Only the first pass
// of a backward real transform runs with others (first_pass_flags()).
namespace {
// The pass prefetches its output. For arrays of at least prefetch_min bytes.
constexpr int PASS_PREFETCH = 1;
// Only for first_pass_flags(): no pass reads this flag. For arrays of at least prefetch_min/2
// bytes.
constexpr int PASS_PREFETCH_IF_FIRST = 2;
// A pass that can store whole 64-byte lines does so. For arrays of at least whole_lines_min bytes.
constexpr int PASS_WHOLE_LINES = 4;
// A radix-4 pass with twiddles holds two rows per 256-bit register, if it can and does not store
// whole lines. For arrays of rows_min to rows_max bytes.
constexpr int PASS_TWO_ROWS = 8;
// The last complex pass holds each element [re | im] in one 256-bit register. There is a flag for
// each radix of this pass: 4, 6 and 8. For arrays of ri_min to ri4_max, ri6_max or ri8_max
// bytes.
constexpr int PASS_RE_IM_4 = 16;
constexpr int PASS_RE_IM_6 = 32;
constexpr int PASS_RE_IM_8 = 64;

// The flags of the first pass of a backward real transform, with the flags of its other passes.
// This pass writes to an array that the transform has not touched before, and that is often not in
// the L1 cache. Without prefetches its stores stall already from half of the threshold on
// (docs/tuning.md). PASS_TWO_ROWS has no effect where l1 is 1. It is left out, because Clang makes
// a longer driver with it.
constexpr int first_pass_flags(int flags)
{
  return (flags & PASS_PREFETCH_IF_FIRST ? PASS_PREFETCH : 0) | (flags & PASS_WHOLE_LINES);
}

// The flags of a kernel are a template argument, F. So the compiler makes a function of its own for
// each set of flags, without tests of flags in its loops. The flags of a pass are known only at run
// time. with_flags() turns them into the template argument.
//
// Example:
//   with_flags<L, 0, PASS_PREFETCH>(
//       flags, [&](auto F) ALWAYS_INLINE_LAMBDA { passf3<F>(l1); });
// calls passf3<PASS_PREFETCH>(l1) if the flags have PASS_PREFETCH and the layout L has prefetches,
// else passf3<0>(l1).

// the flags whose kernels exist in the layout L
template <class L>
constexpr int layout_flags =
    (L::prefetch ? PASS_PREFETCH : 0) | (L::whole_lines ? PASS_WHOLE_LINES : 0) |
    (L::has_wide ? PASS_TWO_ROWS | PASS_RE_IM_4 | PASS_RE_IM_6 | PASS_RE_IM_8 : 0);

// The flags F as a type. The value of an object of this type is a constant, so the object can be a
// template argument.
template <int F> struct FlagSet
{
  constexpr operator int() const { return F; }
};

// Calls call(FlagSet<F>{}). F has the flags Always and those of Choice that are also in flags, each
// only if the layout L has it. The function tests flags once per flag of Choice.
template <class L, int Always, int Choice, class Call>
ALWAYS_INLINE(void) with_flags([[maybe_unused]] int flags, const Call& call)
{
  constexpr int always = Always & layout_flags<L>, choice = Choice & layout_flags<L>;
  if constexpr (choice == 0) {
    call(FlagSet<always>{});
  } else {
    constexpr int flag = choice & -choice;  // the lowest one
    if (flags & flag) with_flags<L, always | flag, choice - flag>(flags, call);
    else with_flags<L, always, choice - flag>(flags, call);
  }
}

// Tells the compiler that condition is true. A kernel uses this function for what the choice of the
// kernel guarantees. If the condition is false, a Debug build stops, and the behaviour of a Release
// build is undefined.
ALWAYS_INLINE(void) assume(bool condition)
{
  assert(condition);
  if (!condition) __builtin_unreachable();
}

// The thresholds of the flags, in bytes. They come from the tuning of a setup (pffft_tuning_t):
// - prefetch_min from prefetch_min_*;
// - whole_lines_min from whole_lines_min_*;
// - rows_min and rows_max from wide_rows_min_* and wide_rows_max_*;
// - ri_min and ri*_max from wide_ri_min_complex and wide_ri*_max_complex, only for complex
//   transforms.
// The last two groups exist only with L::has_wide.
template <bool Wide>
struct PassThresholds
{
  size_t prefetch_min, whole_lines_min;
};

template <>
struct PassThresholds<true> : PassThresholds<false>
{
  size_t rows_min, rows_max;
  size_t ri_min, ri4_max, ri6_max, ri8_max;
};
}  // namespace

#endif  // PFFFT_FFT_PASSES_PASS_POLICY_HPP
