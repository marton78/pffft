// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `CplxBlock` for four lanes: one block of the steps finalize and preprocess, 16 complex
numbers.

`cplx_block.hpp` explains what the two steps compute, what a block is, and in which orders the
spectrum is stored. The loops in `steps_complex.hpp` use this struct for the complex transforms with
four lanes. `cplx_block8.hpp` has the version for eight lanes.

With four lanes, the core of both steps is a Fourier transform of length 4. The functions that move
a block from or to the arrays of the passes transpose two matrices of 4x4 scalars on the way: the
real parts and the imaginary parts.
*/

#ifndef PFFFT_FFT_STEPS_CPLX_BLOCK4_HPP
#define PFFFT_FFT_STEPS_CPLX_BLOCK4_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../layout.hpp"
#include "cplx_block.hpp"

namespace {

/// One block for a layout with four lanes. After `load()` or finalize, the vectors `r3` and `i3`
/// have the real and the imaginary parts for s = 3, and so on (`cplx_block.hpp`).
template <class Backend> struct CplxBlock<Layout<Backend, 4>>
{
  using L      = Layout<Backend, 4>;
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  Reg r0, i0, r1, i1, r2, i2, r3, i3;

  /**
  Stores the block as four elements for the passes, one after the other. This is the last part of
  preprocess.

  @tparam Way  how to store the vectors. `BlockStore::whole` does the same as `BlockStore::plain`
               here.
  @param out   the first element: a vector of real parts, then a vector of imaginary parts

  With `BlockStore::ordered`, the compiler has to keep the first four stores before the other four,
  but only on Apple's CPUs. Otherwise Clang stores the fifth and the sixth vector first, which is
  slow on an M2. On other Arm CPUs, a fixed order is slower (docs/tuning.md).
  */
  template <BlockStore Way> ALWAYS_INLINE(void) store_transposed(Vec* out) const
  {
    CplxBlock x = *this;
    VTRANSPOSE4(x.r0, x.r1, x.r2, x.r3);
    VTRANSPOSE4(x.i0, x.i1, x.i2, x.i3);
    out[0] = x.r0, out[1] = x.i0;
    out[2] = x.r1, out[3] = x.i1;
    if (Way == BlockStore::ordered && apple_arm_target) __asm__ __volatile__("" ::: "memory");
    out[4] = x.r2, out[5] = x.i2;
    out[6] = x.r3, out[7] = x.i3;
  }

  /// Loads a block in the internal order.
  /// @param in  the block: 8 vectors, `r0`, `i0`, `r1`, `i1` and so on
  ALWAYS_INLINE(void) load(const Vec* in)
  {
    r0 = in[0], i0 = in[1];
    r1 = in[2], i1 = in[3];
    r2 = in[4], i2 = in[5];
    r3 = in[6], i3 = in[7];
  }

  /// Stores the block in the internal order.
  /// @param out  the block: 8 vectors, `r0`, `i0`, `r1`, `i1` and so on
  ALWAYS_INLINE(void) store(Vec* out) const
  {
    out[0] = r0, out[1] = i0;
    out[2] = r1, out[3] = i1;
    out[4] = r2, out[5] = i2;
    out[6] = r3, out[7] = i3;
  }

  /// The addresses of a spectrum in the canonical order, one for each of its four streams.
  ///
  /// For block k, the loops in `steps_complex.hpp` load `r0` and `i0` from `s0 + 2 * k`, `r1` and
  /// `i1` from `s1 + 2 * k`, and so on. With these pointers, GCC uses instructions that load or
  /// store two vectors at once. GCC does not do that for an address such as
  /// `in + 2 * (k + s * blocks)`.
  struct OrderedInput
  {
    const Vec *s0, *s1, *s2, *s3;  ///< the starts of the streams
  };

  /// The same as `OrderedInput`, for a spectrum that a loop writes.
  struct OrderedOutput
  {
    Vec *s0, *s1, *s2, *s3;  ///< the starts of the streams
  };

  /// Computes where the four streams of a spectrum start, for a loop that reads the spectrum.
  /// @param in      a spectrum in the canonical order
  /// @param blocks  the number of blocks in the array
  /// @returns the addresses of the four streams
  static ALWAYS_INLINE(OrderedInput) ordered_input(const Vec* in, int blocks)
  {
    return {in, in + 2 * blocks, in + 4 * blocks, in + 6 * blocks};
  }

  /// Computes where the four streams of a spectrum start, for a loop that writes the spectrum.
  /// @param out     the array for a spectrum in the canonical order
  /// @param blocks  the number of blocks in the array
  /// @returns the addresses of the four streams
  static ALWAYS_INLINE(OrderedOutput) ordered_output(Vec* out, int blocks)
  {
    return {out, out + 2 * blocks, out + 4 * blocks, out + 6 * blocks};
  }

  /**
  Loads the next four elements of the output of the passes, and does finalize.

  After the transpose, r_q and i_q are the parts of F_q(m) for four values of m, one in each lane.
  Then the function multiplies by the twiddles w^(q*m). The rest is a forward Fourier transform of
  length 4 over q, in all lanes at once:

      [r0]     [1   1   1   1   0   0   0   0]   [r_0]
      [r1]     [1   0  -1   0   0   1   0  -1]   [r_1]
      [r2]     [1  -1   1  -1   0   0   0   0]   [r_2]
      [r3]  =  [1   0  -1   0   0  -1   0   1] * [r_3]
      [i0]     [0   0   0   0   1   1   1   1]   [i_0]
      [i1]     [0  -1   0   1   1   0  -1   0]   [i_1]
      [i2]     [0   0   0   0   1  -1   1  -1]   [i_2]
      [i3]     [0   1   0  -1   1   0  -1   0]   [i_3]

  The loads and the arithmetic are in one function for a reason. If the loads had a function of
  their own, GCC would keep more values of the scalar code on the stack (32-bit Arm,
  docs/tuning.md).

  @tparam Cursor  the type of the cursor (`steps_complex.hpp`)
  @param cursor   gives the first of the elements. After the call, it is at the next block.
  @param e        the twiddles of the block: the real and the imaginary parts for q = 1, then for q
                  = 2 and q = 3. For q = 0, the twiddles are 1.
  */
  template <class Cursor> ALWAYS_INLINE(void) load_finalized(Cursor& cursor, const Vec* e)
  {
    Reg r[4], i[4];
    for (int q = 0; q < 4; ++q) {
      const Vec* element = cursor.get();
      r[q]               = element[0];
      i[q]               = element[1];
      cursor.advance();
    }
    VTRANSPOSE4(r[0], r[1], r[2], r[3]);
    VTRANSPOSE4(i[0], i[1], i[2], i[3]);
    VCPLXMUL(r[1], i[1], e[0], e[1]);
    VCPLXMUL(r[2], i[2], e[2], e[3]);
    VCPLXMUL(r[3], i[3], e[4], e[5]);
    const Reg sr0 = VADD(r[0], r[2]), dr0 = VSUB(r[0], r[2]);
    const Reg sr1 = VADD(r[1], r[3]), dr1 = VSUB(r[1], r[3]);
    const Reg si0 = VADD(i[0], i[2]), di0 = VSUB(i[0], i[2]);
    const Reg si1 = VADD(i[1], i[3]), di1 = VSUB(i[1], i[3]);
    r0 = VADD(sr0, sr1);
    i0 = VADD(si0, si1);
    r1 = VADD(dr0, di1);
    i1 = VSUB(di0, dr1);
    r2 = VSUB(sr0, sr1);
    i2 = VSUB(si0, si1);
    r3 = VSUB(dr0, di1);
    i3 = VADD(di0, dr1);
  }

  /// Does preprocess: computes the backward Fourier transform of length 4, then multiplies by the
  /// conjugate twiddles. The result is that of the inverse of finalize times 4.
  /// @param e  the twiddles of the block, as for `load_finalized()`
  ALWAYS_INLINE(void) preprocess(const Vec* e)
  {
    const Reg sr0 = VADD(r0, r2), dr0 = VSUB(r0, r2);
    const Reg sr1 = VADD(r1, r3), dr1 = VSUB(r1, r3);
    const Reg si0 = VADD(i0, i2), di0 = VSUB(i0, i2);
    const Reg si1 = VADD(i1, i3), di1 = VSUB(i1, i3);
    r0 = VADD(sr0, sr1);
    i0 = VADD(si0, si1);
    r1 = VSUB(dr0, di1);
    i1 = VADD(di0, dr1);
    r2 = VSUB(sr0, sr1);
    i2 = VSUB(si0, si1);
    r3 = VADD(dr0, di1);
    i3 = VSUB(di0, dr1);
    VCPLXMULCONJ(r1, i1, e[0], e[1]);
    VCPLXMULCONJ(r2, i2, e[2], e[3]);
    VCPLXMULCONJ(r3, i3, e[4], e[5]);
  }
};

}  // namespace

#endif  // PFFFT_FFT_STEPS_CPLX_BLOCK4_HPP
