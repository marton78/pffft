// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The interface of the passes: `CplxPass` and `RealPass`, one struct for each radix, and the
lists of the radices that a layout has.

A transform runs its passes one after the other (`passes.hpp`). Each pass has a radix P, which is a
factor of the length: 2, 3, 4, 5, 6 or 8. For complex transforms, the code of radix P is in the
struct `CplxPass<L, P>`, and for real ones in `RealPass<L, P>`. `L` is the layout. This file
declares the two templates and describes their functions. The structs themselves are specialisations
of the templates, in the files `radix_*.hpp`.

A setup stores the radix of each pass as an int. `RadixList` finds the struct that belongs to this
int. `CplxPassRadices` and `RealPassRadices` are the radices that the passes of a layout can have.

`butterflies.hpp` explains how a pass arranges its data, and the names of the variables.
docs/glossary.md explains the terms.
*/

#ifndef PFFFT_FFT_PASSES_RADIX_HPP
#define PFFFT_FFT_PASSES_RADIX_HPP

#include "../../pffft_config.h"

#include <cassert>
#include <type_traits>

namespace {
/**
The complex pass of radix P. Each radix has a specialisation, in one of the files
`radix_complex_*.hpp`.

@tparam L  the layout
@tparam P  the radix

## The interface

All specialisations of `CplxPass` and `RealPass` have the function `call()`, which runs one pass:

    CplxPass<L, P>::call(flags, ido, l1, in, out, wa, sign)
    RealPass<L, P>::call<D>(flags, ido, l1, in, out, wa)

    flags       the flags of the pass (pass_policy.hpp)
    ido         the number of vectors in a row. A complex element is two vectors, so in a
                complex pass this is twice the ido of the plan, and always even.
    l1          the number of blocks
    in, out     the input and the output, l1*P*ido vectors each. They must not overlap.
    wa          the twiddles of the pass. butterflies.hpp says how they are arranged.
    sign        the sign of the transform (sign_of()), -1 or +1

A complex pass gets the sign as an argument, because its kernels serve both directions. A real pass
has separate kernels for the two directions, so the direction is a template argument.

The passes of radix 8 and 6 are always the last ones in the order of the factors (`factors.hpp`).
There, a row has only one element, and all twiddles are 1. So these passes ignore `wa`, and `ido`
must be 1 in a real pass and 2 in a complex one.

The complex passes of radix 4, 6 and 8 have one more function:

    CplxPass<L, P>::backward_interleaved(flags, l1, in, out)

It runs the last pass of a backward transform and stores the output interleaved. Only these three
radices have it, because with more than one lane the last pass always has one of them.

## The parts of a struct

Most of the structs are built from the same parts. In the simplest ones, the kernel has the loops
itself.

    bfly()       one butterfly, always inlined. Some structs have several, for example one
                 without twiddles. In others, the butterfly is a part of the loops.
    body()       the loops over all blocks and all elements, always inlined. Its arguments say
                 which flags and which direction the loops are for. In some structs, body()
                 chooses between several functions with loops.
    passf3()     a kernel (here of radix 3): a function that is not inlined and has a body()
                 inside. It is a template of the flags, if the pass uses flags.
    call()       chooses the kernel for the flags of the pass, and calls it

In a real pass, the forward and the backward direction have functions of their own. Their names end
in f and b: `bodyf()`, `bodyb()`. The kernels have the names of FFTPACK with the radix at the end:
`passf3` in a complex pass, `radf3` (forward) and `radb3` (backward) in a real one. The names differ
from radix to radix, because tools find a kernel in the compiled library by its name
(benchmarks/symbols.py).

A complex kernel gets the sign of the transform at run time, -1 or +1, and has the loops for both
directions inside. In the loops, the direction is a template argument. So a product with the sign,
such as `sign*wa[i+1]`, is only a change of the sign, or needs no operation at all.

The functions that run the passes get the sign and not the direction, and the kernels get it as a
Scalar. With the direction, the compilers make some of these functions longer. In the kernels, they
also need more stack accesses then.

Other files use the parts too: `short_transform.hpp` calls `body()`, to have the loops of all passes
in one function, and `split_top.hpp` calls the butterflies of the complex passes. `split.hpp` calls
the butterflies `firstf()` and `firstb()` of the real passes of radix 4 and 8.
*/
template <class L, int P> struct CplxPass;

/// The real pass of radix P. Each radix has a specialisation, in one of the files
/// `radix_real_*.hpp`. The comment of `CplxPass` describes the functions.
/// @tparam L  the layout
/// @tparam P  the radix
template <class L, int P> struct RealPass;

/**
A list of radices, for code that knows the radix of a pass only at run time.

Example: this code calls `CplxPass<L, 4>::call(...)` if `p` is 4, and `CplxPass<L, 2>::call(...)` if
`p` is 2.

    RadixList<4, 2>::dispatch(p, [&](auto P) ALWAYS_INLINE_LAMBDA { CplxPass<L, P>::call(...); });

@tparam Radices  the radices, in the order in which `dispatch()` compares them
*/
template <int... Radices> struct RadixList
{
  /// Says whether a radix is in the list.
  /// @param p  the radix
  /// @returns true if the list has `p`
  static constexpr bool has(int p) { return (... || (p == Radices)); }

  /**
  Calls a function with a radix as a compile-time constant.

  @tparam Call  the type of `call`
  @param p      the radix. It must be in the list. If it is not, a Debug build stops, and a Release
                build does nothing.
  @param call   the function to call. Its argument is an object of the type
                `std::integral_constant<int, R>`, where R is the radix equal to `p`. The value of
                this object is part of its type, so `call` can use the object as a template
                argument.

  The fold expression in the function is a chain of comparisons, which ends at the first match.
  */
  template <class Call> static ALWAYS_INLINE(void) dispatch(int p, const Call& call)
  {
    assert(has(p));
    (void) ((p == Radices ? (call(std::integral_constant<int, Radices>{}), true) : false) || ...);
  }
};

/**
The radices of the complex passes in the layout `L`. These are the factors that
`factorize_complex()` (`factors.hpp`) can give.

With four lanes there is no radix 2. The length is then a multiple of 16, so the number of complex
elements is a multiple of 4. If a single 2 is left after the factors 4, there is at least one 4.
Then the last pass has radix 8 or 6, and takes the 2.

`dispatch()` compares the radices in the order of the list. The order matters little. With the 8
first, the shortest real transforms are a bit slower.

@tparam L  the layout
*/
template <class L>
using CplxPassRadices =
    std::conditional_t<L::lanes == 4, RadixList<5, 8, 6, 4, 3>, RadixList<5, 8, 6, 4, 3, 2>>;

/// The radices of the real passes in the layout `L`: the factors that `factorize_real()` can give.
/// Only one lane has radix 2. With four or eight lanes, the number of vectors is a multiple of 8.
/// So a single 2 never comes without a 4, and an 8 or a 6 takes the 2.
/// @tparam L  the layout
template <class L>
using RealPassRadices =
    std::conditional_t<L::lanes == 1, RadixList<5, 8, 6, 4, 3, 2>, RadixList<5, 8, 6, 4, 3>>;
}  // namespace

#endif  // PFFFT_FFT_PASSES_RADIX_HPP
