// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `PairMoves` and two macros: load and store a spectrum in the canonical order as single
complex numbers, for backends where that is faster than whole vectors.

The steps that also reorder, such as `cplx_finalize_reorder()`, have to turn a vector of real parts
and a vector of imaginary parts into interleaved complex numbers in memory, or the other way round.
With four lanes, that is:

    in registers    a = [a0 a1 a2 a3]    b = [b0 b1 b2 b3]
    in memory       a0 b0  a1 b1  a2 b2  a3 b3

There are two ways. Most backends shuffle first and then store two whole vectors, `[a0 b0 a1 b1]`
and `[a2 b2 a3 b3]` (the macros `INTERLEAVE2` and `UNINTERLEAVE2`). The other way stores each
complex number `aj bj` by an instruction of its own. In these files such a number is called a pair
of scalars. This way needs no shuffles between the two halves of a vector. It also makes it simple
to write the parts of a real spectrum that go down (`steps_real.hpp`), because each pair can have
its own address (`steps_real4.hpp`).

So far, only the backend for double with AVX uses pairs. `simd/pf_avx_f64.h` says why. The backend
chooses by its member `pair_access`. The layout makes two constants of it: `L::load_by_pairs` and
`L::store_by_pairs`. `steps_real4.hpp` tests these constants. `steps_complex.hpp` and
`steps_real4.hpp` use the two macros at the end of this file, which test them too.
*/

#ifndef PFFFT_FFT_STEPS_PAIR_ACCESS_HPP
#define PFFFT_FFT_STEPS_PAIR_ACCESS_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../layout.hpp"

namespace {

/**
Loads and stores four complex numbers, each as one pair of scalars at an address of its own.

In registers, the four numbers are a vector `a` with the real parts and a vector `b` with the
imaginary parts. Number j is the pair [a_j, b_j].

With these functions, a caller writes the numbers of a block directly to their places in the
canonical order. For number j of block k (j = 0 ... 3) in a transform with `blocks` blocks, the
place in its part of the canonical order is

    4*k + j                                    if the part goes up
    (4*blocks - 4*k - j) mod (4*blocks)        if the part goes down (steps_real.hpp)

With whole vectors, a part that goes down needs more shuffles (`VSWAPHL`), and each block needs
numbers of the block before it.

@tparam L  a layout with four lanes and `L::load_by_pairs`. `store()` also needs
           `L::store_by_pairs`.
*/
template <class L> struct PairMoves
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  /// Stores four complex numbers.
  /// @param a, b            the real and the imaginary parts
  /// @param p0, p1, p2, p3  the addresses for the numbers 0 to 3. Each must be aligned to two
  ///                        scalars.
  static ALWAYS_INLINE(void) store(Reg a, Reg b, Scalar* p0, Scalar* p1, Scalar* p2, Scalar* p3)
  {
    Reg lo, hi;
    Ops::pairs(a, b, lo, hi);  // [a0 b0 a2 b2], [a1 b1 a3 b3]
    Ops::store_pair_lo(p0, lo);
    Ops::store_pair_lo(p1, hi);
    Ops::store_pair_hi(p2, lo);
    Ops::store_pair_hi(p3, hi);
  }

  /// Loads four complex numbers.
  /// @param p0, p1, p2, p3  the addresses of the numbers 0 to 3. Each must be aligned to two
  ///                        scalars.
  /// @param a, b            get the real and the imaginary parts
  static ALWAYS_INLINE(void) load(const Scalar* p0, const Scalar* p1, const Scalar* p2,
                                  const Scalar* p3, Vec* a, Vec* b)
  {
    Reg t0 = Ops::load_pairs(p0, p2), t1 = Ops::load_pairs(p1, p3);
    Ops::pairs(t0, t1, *a, *b);
  }
};

}  // namespace

// ---- Macros that use pairs of scalars if the backend has them ----

// These are macros and not functions, because functions make some loops of GCC longer. For AVX and
// double, a local variable for the pointer to the scalars would do the same, and so would the
// function as_scalars(). So the macros have the casts themselves.

/// Stores four complex numbers next to each other: the vector `a` has their real parts, `b` their
/// imaginary parts, and `p` points to the two vectors in memory. The layout `L` must be in scope.
#define INTERLEAVE2_TO(a, b, p)                                              \
  do {                                                                       \
    if constexpr (L::store_by_pairs)                                         \
      PairMoves<L>::store(a, b, static_cast<Scalar*>(static_cast<void*>(p)), \
                          static_cast<Scalar*>(static_cast<void*>(p)) + 2,   \
                          static_cast<Scalar*>(static_cast<void*>(p)) + 4,   \
                          static_cast<Scalar*>(static_cast<void*>(p)) + 6);  \
    else INTERLEAVE2(a, b, (p)[0], (p)[1]);                                  \
  } while (0)

/// Loads four complex numbers that are next to each other: the reverse of `INTERLEAVE2_TO`. `a`
/// gets the real parts, `b` the imaginary parts.
#define UNINTERLEAVE2_FROM(p, a, b)                                                                \
  do {                                                                                             \
    if constexpr (L::load_by_pairs)                                                                \
      PairMoves<L>::load(static_cast<const Scalar*>(static_cast<const void*>(p)),                  \
                         static_cast<const Scalar*>(static_cast<const void*>(p)) + 2,              \
                         static_cast<const Scalar*>(static_cast<const void*>(p)) + 4,              \
                         static_cast<const Scalar*>(static_cast<const void*>(p)) + 6, &(a), &(b)); \
    else UNINTERLEAVE2((p)[0], (p)[1], a, b);                                                      \
  } while (0)

#endif  // PFFFT_FFT_STEPS_PAIR_ACCESS_HPP
