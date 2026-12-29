// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The passes by their radix: CplxPass and RealPass, and RadixList, which finds the pass for a
// radix.
//
// Contract: A pass of radix P reads l1*P*ido vectors from in and writes as many to out. The two
// arrays do not overlap.

#ifndef PFFFT_FFT_PASSES_RADIX_HPP
#define PFFFT_FFT_PASSES_RADIX_HPP

#include "../../pffft_config.h"

#include <cassert>
#include <type_traits>

namespace {
// The passes of radix P, in the layout L. Each radix has a specialisation, in the files
// radix_*.hpp. All specialisations have the same interface:
//
//   CplxPass<L, P>::call(flags, ido, l1, in, out, wa, direction)
//   RealPass<L, P>::call<D>(flags, ido, l1, in, out, wa)
//   CplxPass<L, P>::backward_interleaved(flags, l1, in, out)
//
//   flags      the flags of the pass (pass_policy.hpp)
//   ido        the vectors per row. A complex element has two, so ido is even in the complex
//              passes.
//   l1         the number of blocks
//   wa         the twiddles of the pass
//   direction  the direction of the transform. A complex kernel serves both, so call() gets the
//              direction as an argument. The real passes have a kernel for each.
//
// butterflies.hpp explains rows, blocks and wa. Each function picks a kernel, which is a function
// out of line. A pass whose kernels do not depend on the flags ignores them. The passes of radix 8
// and 6 have no twiddles and ignore wa. They run only where a row has one element.
//
// The complex kernels get the sign of the direction (sign_of) as a Scalar, not the direction. With
// the direction, the compilers make some of them longer, with more stack accesses.
//
// backward_interleaved is the last pass of a backward transform, with its output interleaved. Only
// the radices 8, 6 and 4 have it.
template <class L, int P> struct CplxPass;
template <class L, int P> struct RealPass;

// A list of radices, for code that knows the radix p of a pass only at run time.
//
// Example:
//   RadixList<4, 2>::dispatch(p, [&](auto P) ALWAYS_INLINE_LAMBDA { CplxPass<L, P>::call(...); });
// calls CplxPass<L, 4>::call(...) if p is 4, and CplxPass<L, 2>::call(...) if p is 2.
template <int... Radices> struct RadixList
{
  static constexpr bool has(int p) { return (... || (p == Radices)); }

  // Calls call(std::integral_constant<int, R>{}) for the radix R of the list that is equal to p.
  // The value of this object is a constant, so call can use the object as a template argument. The
  // fold expression is a chain of comparisons that ends at the first match. If the list does not
  // have p, a Debug build stops, and a Release build does nothing.
  template <class Call> static ALWAYS_INLINE(void) dispatch(int p, const Call& call)
  {
    assert(has(p));
    (void) ((p == Radices ? (call(std::integral_constant<int, Radices>{}), true) : false) || ...);
  }
};

// The radices of the passes in the layout L. They are the factors that factorize_real and
// factorize_complex make (factors.hpp). With four lanes there is no 2: the number of vectors is a
// multiple of 8 in a real transform and of 4 in a complex one, so an 8 or a 6 takes the 2.
//
// dispatch compares in this order. The order matters little: with the 8 first, the
// shortest real transforms are a bit slower.
template <class L>
using CplxPassRadices =
    std::conditional_t<L::lanes == 4, RadixList<5, 8, 6, 4, 3>, RadixList<5, 8, 6, 4, 3, 2>>;

// The same for the real passes. With eight lanes, the number of vectors is a multiple of 16, so an
// 8 or a 6 takes the 2 there too.
template <class L>
using RealPassRadices =
    std::conditional_t<L::lanes == 1, RadixList<5, 8, 6, 4, 3, 2>, RadixList<5, 8, 6, 4, 3>>;
}  // namespace

#endif  // PFFFT_FFT_PASSES_RADIX_HPP
