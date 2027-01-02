// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The flags of a pass: they say in which way the pass uses the memory and the registers, and
they select the compiled function (the kernel) that runs.

A pass of the FFT can move its data in several ways that all give the same result. For example, it
can prefetch its output, or hold two vectors in one 256-bit register. Which way is the fastest
depends on the CPU and on the size of the array. So each special way has a flag, which is one bit of
an int, and pffft decides for each pass which flags are set. docs/glossary.md explains the terms
that are used here, such as pass, kernel, layout and threshold.

The flags go through the code like this:

1. When a program makes a setup, `Setup::pass_flags()` (`setup.hpp`) compares the size of the array
   that a pass gets with the thresholds in `PassThresholds`. The result is the int `Pass::flags`
   (`passes.hpp`), which the setup keeps for each pass.
2. When a transform runs, a loop over its passes (`passes.hpp`, `split.hpp`) gives this int to the
   function `call()` of the struct of the radix, `CplxPass<L, P>` or `RealPass<L, P>`
   (`radix_*.hpp`).
3. `call()` calls `with_flags()`, which turns the int into a template argument `F`. So there is one
   kernel for each set of flags, and the loops in the kernels do not test flags.

The kernels for all sets of flags give the same bits, if the compiler fuses a product and a sum only
within one expression (contraction, see the glossary and `butterflies.hpp`).

This file also has the functions that the kernels use for prefetching, and `assume()`.
*/

#ifndef PFFFT_FFT_PASSES_PASS_POLICY_HPP
#define PFFFT_FFT_PASSES_PASS_POLICY_HPP

#include "../../pffft_config.h"
#include "../layout.hpp"

#include <cassert>
#include <cstddef>

// ---- Prefetches ----

/*
If the array of a transform is larger than the L1 cache, a pass spends much of its time waiting for
its stores: each iteration of its loop writes to 2 to 8 output streams, and the lines of these
streams are not in the cache. So the pass prefetches the lines that it will write soon.
docs/tuning.md ("Prefetches") has the measurements. The instruction is a prefetch for reading,
because a prefetch for writing is not faster here. The kernels with the flag PASS_RE_IM_8 need
another kind of prefetch as well, see prefetch_rows_to_write().

These passes do not prefetch:
- Passes over small arrays. In the L1 cache, a prefetch only costs time. The limits are the
  thresholds prefetch_min_real and prefetch_min_complex (pffft_tuning_t). The first pass of a
  backward real transform is an exception, its limit is half as large (the flag
  PASS_PREFETCH_IF_FIRST below).
- The complex passes of radix 5. For float they lose about as much by prefetches as they gain for
  double.
- All passes in a layout where L::prefetch is false: the SIMD backend has no function prefetch(), or
  prefetch_output_code is false (pffft_config.h).

The setup decides whether a pass prefetches, by the flag PASS_PREFETCH. If each kernel compared the
size of the array with the limit, short transforms would be slower.
*/

namespace {
/// How far ahead of its stores a pass prefetches, in bytes. This number is a constant, so that the
/// compiler can make it a part of the prefetch instruction.
constexpr int PF_PREFETCH_DIST = 128;

/**
Prefetches one cache line for each of several pointers.

A kernel calls this function in each iteration, with the addresses that the iteration writes, but
only if the kernel has the flag `PASS_PREFETCH`:

    if (F & PASS_PREFETCH) prefetch<L, +1>(y0, y2);

@tparam L    the layout. If `L::prefetch` is false, the function does nothing.
@tparam Dir  the direction of the loop: +1 prefetches the line `PF_PREFETCH_DIST` bytes after each
             pointer, -1 the line before it. -1 is for streams that the loop writes from the end to
             the start.
@tparam P    the types of the pointers
@param p     the pointers

The test of the flag must stand in the kernel, and not in this function. Otherwise the kernels
without the flag would compute the arguments and not use them. This should make no difference, but
Clang then compiles some loops of radix 4 and 6 for 64-bit Arm to more instructions.

Near the ends of an array, the prefetched address lies outside the array. The CPU allows that: a
prefetch never faults. But C++ does not allow a program to compute such a pointer. So
`Transform::transform_with_work()` hides from the compiler which arrays the pointers belong to; a
comment there explains how. It would also be possible to compute the address as an integer, which
C++ allows. But then Clang does not make the distance a part of the instruction, and each prefetch
costs one instruction more.

The parameters are references to pointers. In some backends, Clang gives pointers by value the error
align-mismatch: the deduced type `P` points to vectors with a larger alignment than `L::Vec` has.
The larger alignment does no harm, because the function uses only the addresses.
*/
template <class L, int Dir, class... P> ALWAYS_INLINE(void) prefetch([[maybe_unused]] const P&... p)
{
  if constexpr (L::prefetch)
    (L::Ops::prefetch(reinterpret_cast<const char*>(p) + Dir * PF_PREFETCH_DIST), ...);
}

/// Prefetches one cache line for each of `N` output rows, by `prefetch<L, +1>()`.
///
/// The function calls itself instead of using a loop. With a loop, Clang keeps some of the
/// addresses on the stack and loads them again.
///
/// @tparam L        the layout
/// @tparam N        the number of rows
/// @param row0      the first row
/// @param distance  the distance from one row to the next one, counted in vectors
template <class L, int N>
ALWAYS_INLINE(void) prefetch_rows(const Vec_t<L>* row0, int distance)
{
  if constexpr (N > 1) prefetch_rows<L, N - 1>(row0, distance);
  prefetch<L, +1>(row0 + (N - 1) * distance);
}

/**
Prefetches the cache lines at the start of `N` rows for writing.

Unlike `prefetch_rows()`, this function prefetches the lines at the pointers themselves, and not
`PF_PREFETCH_DIST` bytes later. The kernels with the flag `PASS_RE_IM_8` use the function if the 8
lines that an iteration writes have to go to the same place in the L1 cache, which has no room for
all of them. This depends on the length of the transform (`radix_complex_8_6.hpp`).

@tparam L        a layout with `L::has_wide`
@tparam N        the number of rows
@param row0      the first row
@param distance  the distance from one row to the next one, counted in vectors
*/
template <class L, int N>
ALWAYS_INLINE(void) prefetch_rows_to_write(const Vec_t<L>* row0, int distance)
{
  if constexpr (N > 1) prefetch_rows_to_write<L, N - 1>(row0, distance);
  L::Wide::prefetchw(row0 + (N - 1) * distance);
}
}  // namespace

// ---- The flags ----

/*
Setup::pass_flags() computes the flags when a setup is made. The flags depend on the size in bytes
of the array that a pass gets, and on the thresholds in PassThresholds, such as prefetch_min. Only
flags for which the layout has kernels are set. A pass ignores flags that do not concern it, for
example flags for another radix.

All passes of a transform have the same flags, because all get arrays of the same size. There are
two exceptions:
- In a split transform, a pass gets only a block of the array. The passes of a leaf block all have
  the same flags, but the passes of the levels above can have others.
- The first pass of a backward real transform runs with the flags from first_pass_flags().

PASS_PREFETCH, PASS_PREFETCH_IF_FIRST and PASS_WHOLE_LINES only help if the data do not fit in the
L1 cache. A build without long_transform_code (pffft_config.h) has no kernels for them. It keeps the
other flags: PASS_TWO_ROWS is for arrays that fit in the L1 cache, and PASS_RE_IM_* helps at nearly
all sizes.
*/

namespace {
/// The pass prefetches its output. Set for arrays of at least `prefetch_min` bytes.
constexpr int PASS_PREFETCH = 1;

/// The pass prefetches its output if it is the first pass of a backward real transform. Other
/// passes ignore the flag. Set for arrays of at least `prefetch_min / 2` bytes. No kernel knows
/// this flag: `first_pass_flags()` turns it into `PASS_PREFETCH`.
constexpr int PASS_PREFETCH_IF_FIRST = 2;

/// The pass writes each output stream in whole 64-byte lines, if it has a kernel that can do so.
/// Set for arrays of at least `whole_lines_min` bytes.
constexpr int PASS_WHOLE_LINES = 4;

/// A pass of radix 4 with twiddles works on two blocks at a time. Each 256-bit register holds a
/// vector of the first block and the same vector of the second block (`butterflies.hpp`). Set for
/// arrays of `rows_min` to `rows_max` bytes. The flag has no effect if the pass has
/// `PASS_WHOLE_LINES` too, or if the number of blocks (`l1`) is odd. Only layouts with
/// `L::has_wide_rows` have such kernels, and the passes of real transforms only if `wide_real_rows`
/// is true too (`pffft_config.h`).
constexpr int PASS_TWO_ROWS = 8;

/// The last pass of a complex transform holds the real and the imaginary vector of an element in
/// one 256-bit register, [re | im] (`butterflies.hpp`). There is one flag for each radix that the
/// last pass can have. This one is for radix 4. Set for arrays of `ri_min` to `ri4_max` bytes.
constexpr int PASS_RE_IM_4 = 16;

/// `PASS_RE_IM_4` for radix 6. Set for arrays of `ri_min` to `ri6_max` bytes.
constexpr int PASS_RE_IM_6 = 32;

/// `PASS_RE_IM_4` for radix 8. Set for arrays of `ri_min` to `ri8_max` bytes.
constexpr int PASS_RE_IM_8 = 64;

/**
Computes the flags for the first pass of a backward real transform.

This pass prefetches from `prefetch_min / 2` bytes on (`PASS_PREFETCH_IF_FIRST`), the other passes
from `prefetch_min` on. The pass writes to an array that the transform has not used before, and
which is often not in the L1 cache. So without prefetches, its stores already have to wait at this
size (docs/tuning.md).

@param flags  the flags of this pass from the setup
@returns `PASS_PREFETCH` if `flags` has `PASS_PREFETCH_IF_FIRST`, and `PASS_WHOLE_LINES` if `flags`
         has `PASS_WHOLE_LINES`. All other flags are removed. `PASS_TWO_ROWS` would have no effect,
         because this pass has only one block (`l1` is 1). But if `PASS_TWO_ROWS` stays, Clang
         compiles the function that calls the passes to more instructions.
*/
constexpr int first_pass_flags(int flags)
{
  return (flags & PASS_PREFETCH_IF_FIRST ? PASS_PREFETCH : 0) | (flags & PASS_WHOLE_LINES);
}

/**
Computes the flags for the loops over rows with one pair (`ido` = 3) in the real passes of radix 3
and 4.

These loops prefetch their output only in single precision. In double precision, the prefetches made
most transforms slower on Intel's CPUs (see docs/tuning.md).

@tparam L     the layout
@param flags  the flags of the pass
@returns `flags`, in double precision without `PASS_PREFETCH`
*/
template <class L> constexpr int one_pair_flags(int flags)
{
  return sizeof(Scalar_t<L>) == sizeof(float) ? flags : flags & ~PASS_PREFETCH;
}

// ---- From the flags to a kernel ----

/// The flags whose kernels exist in the layout `L`, combined into one int.
template <class L>
constexpr int layout_flags =
    (L::prefetch ? PASS_PREFETCH : 0) | (L::whole_lines ? PASS_WHOLE_LINES : 0) |
    (L::has_wide_rows ? PASS_TWO_ROWS : 0) |
    (L::has_wide ? PASS_RE_IM_4 | PASS_RE_IM_6 | PASS_RE_IM_8 : 0);

/// A set of flags as a type. An object of this type converts to the int `F`. This int is a
/// compile-time constant even if the object is a function parameter, so the object can be used as a
/// template argument: `kernel<F>()`.
/// @tparam F  the flags
template <int F> struct FlagSet
{
  /// The flags as an int.
  /// @returns `F`
  constexpr operator int() const { return F; }
};

/**
Turns flags that are known only at run time into a template argument, and calls a function with it.

Example: this code calls `passf3<PASS_PREFETCH>(l1)` if `flags` has `PASS_PREFETCH` and the layout
has prefetches, and `passf3<0>(l1)` otherwise.

    with_flags<L, 0, PASS_PREFETCH>(flags, [&](auto F) ALWAYS_INLINE_LAMBDA { passf3<F>(l1); });

@tparam L       the layout. Flags that it does not have (`layout_flags`) are left out.
@tparam Always  flags that the function always gets
@tparam Choice  flags that the function gets if they are set in `flags`
@tparam Call    the type of `call`
@param flags    the flags of the pass. Flags that are not in `Choice` are ignored.
@param call     the function to call. Its argument is a `FlagSet` object.

`with_flags()` tests one flag of `Choice` and calls itself for the others. So `flags` is tested once
for each flag in `Choice`, and the compiler makes one version of `call` for each possible set of
flags.
*/
template <class L, int Always, int Choice, class Call>
ALWAYS_INLINE(void) with_flags([[maybe_unused]] int flags, const Call& call)
{
  constexpr int always = Always & layout_flags<L>, choice = Choice & layout_flags<L>;
  if constexpr (choice == 0) {
    call(FlagSet<always>{});
  } else {
    constexpr int flag = choice & -choice;  // the lowest flag in choice
    if (flags & flag) with_flags<L, always | flag, choice - flag>(flags, call);
    else with_flags<L, always, choice - flag>(flags, call);
  }
}

/**
`with_flags()` for a pass of radix 4, whose kernels for whole lines can also prefetch.

Some of these kernels never run with the rows of `pffft_tuning.h` (`../chosen_kernels.hpp`):
- A real pass that stores whole lines always has the flag `PASS_PREFETCH`, too.
- A complex pass that stores whole lines never has it if `L::beside_eight` is true.

So the function leaves out the kernels for the other case. `all_kernels` keeps them.

@tparam L         the layout
@tparam Always    flags that the function always gets
@tparam Lines     `PASS_WHOLE_LINES`, or 0 if the pass has no kernels for it
@tparam Real      whether this is a pass of a real transform
@tparam Call      the type of `call`
@param flags      the flags of the pass. All but `Lines` and `PASS_PREFETCH` are ignored.
@param call       the function to call. Its argument is a `FlagSet` object.
*/
template <class L, int Always, int Lines, bool Real, class Call>
ALWAYS_INLINE(void) with_line_flags(int flags, const Call& call)
{
  constexpr int  lines    = Lines & layout_flags<L>;
  constexpr bool one_case = L::prefetch && lines != 0 && (Real ? !all_kernels : L::beside_eight);
  if constexpr (!one_case) with_flags<L, Always, Lines | PASS_PREFETCH>(flags, call);
  else if (flags & lines)
    with_flags<L, Always | lines | (Real ? PASS_PREFETCH : 0), 0>(flags, call);
  else with_flags<L, Always, PASS_PREFETCH>(flags, call);
}

/// Tells the compiler that a condition is true, so that the compiler can leave out the code for the
/// other case. The kernels use this function for facts that follow from the choice of the kernel,
/// for example `assume(ido == 2)`.
/// @param condition  the condition. If it is false, a Debug build stops. In a Release build, the
///                   behaviour is then undefined.
ALWAYS_INLINE(void) assume(bool condition)
{
  assert(condition);
  if (!condition) __builtin_unreachable();
}

// ---- The thresholds ----

/**
The limits that decide which flags a pass gets, in bytes of the array that the pass gets.

`Setup::kind_of()` copies them from the tuning of the setup (`pffft_tuning_t`), which has separate
values for real and for complex transforms:

    member              flag                                   field of pffft_tuning_t
    prefetch_min        PASS_PREFETCH, PASS_PREFETCH_IF_FIRST  prefetch_min_*
    whole_lines_min     PASS_WHOLE_LINES                       whole_lines_min_*
    rows_min, rows_max  PASS_TWO_ROWS                          wide_rows_min_*, wide_rows_max_*
    ri_min              PASS_RE_IM_4, _6 and _8                wide_ri_min_complex
    ri4_max             PASS_RE_IM_4                           wide_ri4_max_complex
    ri6_max             PASS_RE_IM_6                           wide_ri6_max_complex
    ri8_max             PASS_RE_IM_8                           wide_ri8_max_complex

The * stands for `real` or `complex`. Real transforms have no [re | im] kernels: for them `ri_min`
is SIZE_MAX, which means never.

@tparam Wide  the constant `L::has_wide` of the layout. If it is false, the layout has no kernels
              for `PASS_TWO_ROWS` and `PASS_RE_IM_*`, and this struct lacks the members for these
              flags.
*/
template <bool Wide>
struct PassThresholds
{
  size_t prefetch_min, whole_lines_min;
};

/// The thresholds for layouts with `L::has_wide`: `prefetch_min` and `whole_lines_min` from the
/// base struct, and the members for the kernels with 256-bit registers.
template <>
struct PassThresholds<true> : PassThresholds<false>
{
  size_t rows_min, rows_max;
  size_t ri_min, ri4_max, ri6_max, ri8_max;
};
}  // namespace

#endif  // PFFFT_FFT_PASSES_PASS_POLICY_HPP
