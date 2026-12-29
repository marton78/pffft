// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The canonical order of a spectrum by pairs: how the steps that are fused with zreorder load and
// store the pairs [re im] of the canonical order.
//
// Contract: PairMoves moves pairs of scalars and belongs to a backend with such instructions:
// L::load_by_pairs, L::store_by_pairs (AVX double, simd/pf_avx_f64.h). The two macros below take
// PairMoves where the layout has it, and whole vectors elsewhere.

#ifndef PFFFT_FFT_STEPS_PAIR_ACCESS_HPP
#define PFFFT_FFT_STEPS_PAIR_ACCESS_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../layout.hpp"

namespace {

// Four complex numbers, their real parts in the vector a and their imaginary parts in b, are four
// pairs [a[j], b[j]], j = 0..3. A vector holds two pairs. store() puts each pair at an address of
// its own, and load() takes each pair from an address of its own.
//
// Pair q of block k is pair 4k + q of a stream that goes up, and pair (4n - 4k - q) mod 4n of a
// stream that goes down, for n blocks. With whole vectors, the streams that go down need VSWAPHL,
// and a carry from block to block.
template <class L> struct PairMoves
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  // pair j to pj
  static ALWAYS_INLINE(void) store(Reg a, Reg b, Scalar* p0, Scalar* p1, Scalar* p2, Scalar* p3)
  {
    Reg lo, hi;
    Ops::pairs(a, b, lo, hi);  // [a0 b0 a2 b2], [a1 b1 a3 b3]
    Ops::store_pair_lo(p0, lo);
    Ops::store_pair_lo(p1, hi);
    Ops::store_pair_hi(p2, lo);
    Ops::store_pair_hi(p3, hi);
  }

  // pair j from pj
  static ALWAYS_INLINE(void) load(const Scalar* p0, const Scalar* p1, const Scalar* p2,
                                  const Scalar* p3, Vec* a, Vec* b)
  {
    Reg t0 = Ops::load_pairs(p0, p2), t1 = Ops::load_pairs(p1, p3);
    Ops::pairs(t0, t1, *a, *b);
  }
};

}  // namespace

// INTERLEAVE2(a, b, p[0], p[1]) and UNINTERLEAVE2(p[0], p[1], a, b), by pairs where the backend has
// them. With functions instead of these macros, some loops of GCC get longer. With a local variable
// for the scalar pointer, or with as_scalars(), some loops of GCC for AVX double get longer.

#define INTERLEAVE2_TO(a, b, p)                                              \
  do {                                                                       \
    if constexpr (L::store_by_pairs)                                         \
      PairMoves<L>::store(a, b, static_cast<Scalar*>(static_cast<void*>(p)), \
                          static_cast<Scalar*>(static_cast<void*>(p)) + 2,   \
                          static_cast<Scalar*>(static_cast<void*>(p)) + 4,   \
                          static_cast<Scalar*>(static_cast<void*>(p)) + 6);  \
    else INTERLEAVE2(a, b, (p)[0], (p)[1]);                                  \
  } while (0)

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
