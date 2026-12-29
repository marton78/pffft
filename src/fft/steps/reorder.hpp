// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// zreorder: from the internal order of a transform's output to the canonical order, and back. The
// vector code is in RealSteps::zreorder and CplxSteps::zreorder.
//
// Contract: The input and the output of zreorder are different arrays. Only with one lane they can
// be the same.

#ifndef PFFFT_FFT_STEPS_REORDER_HPP
#define PFFFT_FFT_STEPS_REORDER_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "../setup.hpp"
#include "steps_complex.hpp"
#include "steps_real.hpp"
#include "steps_real4.hpp"
#include "steps_real8.hpp"

#include <cassert>
#include <cstddef>

namespace {

// zreorder for a layout
template <class L> struct Reorder
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Scalar = Scalar_t<L>;

  static constexpr int lanes = L::lanes;

  // zreorder without vectors (L::zreorder_by_scalars). Both orders have four streams of groups. A
  // group is four complex numbers. In the internal order, a block has one group of each stream, and
  // a group is four real parts, then four imaginary parts. In the canonical order, one stream
  // follows the other, and a group is four pairs [re im].
  //
  // move_stream moves one stream. The streams 1 and 3 of a real transform go down: the numbers
  // 0 1 2 ... n-1 of the internal order are the numbers 0 n-1 ... 2 1 of the canonical order. So
  // number 0 of an output group comes from another input group than the numbers 1 to 3.
  //
  // The stores are volatile, so that the compiler keeps them in the order of the addresses, and
  // does not make vectors of them.
  template <Direction D, bool down>
  static ALWAYS_INLINE(void) move_stream(ptrdiff_t groups, const Scalar* in, Scalar* out)
  {
    constexpr bool forward = D == PFFFT_FORWARD;
    constexpr int  group = 2 * lanes, block = lanes * group;
    // in the input: from a number to the next one, and from a real part to its imaginary part
    constexpr int next = forward ? 1 : 2, imag = forward ? lanes : 1;

    const Scalar* before = in;  // down: the input group that has number 0 of the output group
    for (ptrdiff_t k = 0; k < groups; ++k) {
      const Scalar*    from = in + (down ? groups - 1 - k : k) * (forward ? block : group);
      volatile Scalar* to   = out + k * (forward ? group : block);
#pragma GCC unroll 8
      for (int j = 0; j < group; ++j) {
        const int     i  = forward ? j / 2 : j % lanes;
        const bool    im = forward ? j % 2 == 1 : j >= lanes;
        const Scalar* re = !down ? from + next * i : i == 0 ? before : from + next * (lanes - i);
        to[j]            = re[im ? imag : 0];
      }
      before = from;
    }
  }

  template <Direction D>
  static ALWAYS_INLINE(void) move_streams(bool real, ptrdiff_t blocks, const Scalar* in,
                                          Scalar* out)
  {
    static_assert(lanes == 4, "eight lanes have another internal order");
    constexpr bool  forward = D == PFFFT_FORWARD;
    const ptrdiff_t group = 2 * lanes, stream = blocks * group;
    for (int s = 0; s < 4; ++s) {
      const Scalar* from = in + s * (forward ? group : stream);
      Scalar*       to   = out + s * (forward ? stream : group);
      if (real && s % 2 == 1) move_stream<D, true>(blocks, from, to);
      else move_stream<D, false>(blocks, from, to);
    }
  }

  static ALWAYS_INLINE(void) zreorder(const Setup<L>* setup, const Scalar* in, Scalar* out,
                                      Direction direction)
  {
    if constexpr (lanes == 1) {
      const int N = setup->N;
      if (setup->transform == PFFFT_COMPLEX) {
        for (int k = 0; k < 2 * N; ++k) out[k] = in[k];
        return;
      } else if (direction == PFFFT_FORWARD) {
        Scalar x_N = in[N - 1];
        for (int k = N - 1; k > 1; --k) out[k] = in[k - 1];
        out[0] = in[0];
        out[1] = x_N;
      } else {
        Scalar x_N = in[1];
        for (int k = 1; k < N - 1; ++k) out[k] = in[k + 1];
        out[0]     = in[0];
        out[N - 1] = x_N;
      }
    } else {
      // The blocks of the internal order. The division is unsigned, and the count has the size of a
      // pointer: so the compiler needs fewer instructions before the loops. For short transforms
      // this matters.
      const ptrdiff_t blocks = unsigned(setup->Ncvec) / lanes;
      const Vec*      vin    = as_vectors<L>(in);
      Vec*            vout   = as_vectors<L>(out);
      assert(in != out && VALIGNED(in) && VALIGNED(out));
      if constexpr (L::zreorder_by_scalars) {
        const bool real = setup->transform == PFFFT_REAL;
        if (direction == PFFFT_FORWARD) move_streams<PFFFT_FORWARD>(real, blocks, in, out);
        else move_streams<PFFFT_BACKWARD>(real, blocks, in, out);
        return;
      }
      if (L::has_real && setup->transform == PFFFT_REAL) {
        if constexpr (L::has_real)
          RealSteps<L>::zreorder(blocks, vin, vout, direction, setup->whole_lines());
      } else {
        CplxSteps<L>::zreorder(blocks, vin, vout, direction);
      }
    }
  }
};

}  // namespace

#endif  // PFFFT_FFT_STEPS_REORDER_HPP
