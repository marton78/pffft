// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `Reorder::zreorder()`: brings a spectrum from the internal order to the canonical one, or
back.

Two callers use this function: the C function `pffft_zreorder()` (`api.hpp`), and the ordered real
transforms with one lane (`transform.hpp`). The ordered transforms with more lanes do not call it.
They reorder the spectrum together with the step finalize or preprocess, in one sweep
(`steps_complex.hpp`, `steps_real4.hpp` and `steps_real8.hpp`).

What there is to do depends on the layout:
- With four or eight lanes, `zreorder()` in most cases calls a function that moves whole vectors:
  `CplxSteps::zreorder()` for complex transforms, `RealSteps::zreorder()` for real ones.
- If `L::zreorder_by_scalars` is true, the function moves single scalars instead. This is so for
  double on RISC-V, if a vector takes two registers. There, a loop that moves vectors takes several
  times as long (docs/tuning.md).
- With one lane, the internal order is the order in which the passes leave the spectrum: the
  canonical order in a complex transform, the FFTPACK order in a real one.

`cplx_block.hpp` explains the internal order of the complex transforms, `steps_real.hpp` that of the
real ones. docs/glossary.md explains the terms.
*/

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

/// The functions that reorder the spectra of a layout.
/// @tparam L  the layout
template <class L> struct Reorder
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Scalar = Scalar_t<L>;

  static constexpr int lanes = L::lanes;

  /**
  Moves the numbers of one part of the spectrum, scalar by scalar.

  The spectrum has four parts. In the canonical order, a part is a quarter of the array. In the
  internal order, a part has two vectors of every block. The function counts in units of four
  complex numbers, which the code calls a group:

      internal order      re0 re1 re2 re3 im0 im1 im2 im3    then groups of the other parts
      canonical order     re0 im0 re1 im1 re2 im2 re3 im3    then the next group of this part

  If the part goes down, the numbers 0, 1, 2, ... of the internal order are at the places 0, h-1,
  h-2, ..., 1 of the part in the canonical order. Here h is the length of the part in complex
  numbers (`steps_real.hpp`). So the last three numbers of an output group come from one input
  group, and the first number comes from another one, `before`.

  @tparam D          forward: from the internal to the canonical order; backward: the other way
  @tparam down       whether the part goes down
  @param groups      the number of groups in the part. This is also the number of blocks in the
                     array.
  @param in          the first group of the part in the input
  @param out         the first group of the part in the output

  The stores are volatile. So the compiler keeps them in the order of the addresses, and does not
  make vectors of them. Otherwise GCC makes vectors again, which is much slower (docs/tuning.md).
  */
  template <Direction D, bool down>
  static ALWAYS_INLINE(void) move_stream(ptrdiff_t groups, const Scalar* in, Scalar* out)
  {
    constexpr bool forward = D == PFFFT_FORWARD;
    constexpr int  group = 2 * lanes, block = lanes * group;
    // Steps in the input, in scalars: next goes from a number to the one after it, imag from a real
    // part to its imaginary part.
    constexpr int next = forward ? 1 : 2, imag = forward ? lanes : 1;

    const Scalar* before = in;  // if down: the input group with number 0 of the output group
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

  /// Moves the four parts of a spectrum, one after the other, scalar by scalar.
  /// @tparam D          forward: from the internal to the canonical order; backward: the other way
  /// @param real        whether the transform is real. Then the parts 1 and 3 go down.
  /// @param blocks      the number of blocks in the array
  /// @param in          the spectrum
  /// @param out         the spectrum in the other order. Must be another array.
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

  /// Copies a spectrum and changes its order.
  /// @param setup      the setup of the transform
  /// @param in         the spectrum
  /// @param out        the spectrum in the other order. With one lane, it can be the same array as
  ///                   `in`, else it must be another one.
  /// @param direction  forward: from the internal to the canonical order; backward: the other way
  static ALWAYS_INLINE(void) zreorder(const Setup<L>* setup, const Scalar* in, Scalar* out,
                                      Direction direction)
  {
    if constexpr (lanes == 1) {
      const int N = setup->N;
      if (setup->transform == PFFFT_COMPLEX) {
        for (int k = 0; k < 2 * N; ++k) out[k] = in[k];
        return;
      } else if (direction == PFFFT_FORWARD) {
        // From the FFTPACK order: F(N/2) moves from the end to the place 1, and the numbers between
        // move up by one place. The loop starts at the end, so it also works in place.
        Scalar x_N = in[N - 1];
        for (int k = N - 1; k > 1; --k) out[k] = in[k - 1];
        out[0] = in[0];
        out[1] = x_N;
      } else {
        // the other way
        Scalar x_N = in[1];
        for (int k = 1; k < N - 1; ++k) out[k] = in[k + 1];
        out[0]     = in[0];
        out[N - 1] = x_N;
      }
    } else {
      // The division is unsigned, and the count has the size of a pointer. So the compiler needs
      // fewer instructions before the loops, which matters for short transforms.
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
