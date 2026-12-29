// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `CplxBlock` for eight lanes: one block of the steps finalize and preprocess, 64 complex
numbers.

`cplx_block.hpp` explains what the two steps compute, what a block is, and in which orders the
spectrum is stored. The loops in `steps_complex.hpp` use this struct for the complex transforms with
eight lanes. The real transforms with eight lanes use it too (`steps_real8.hpp`), because their step
has the same formula.

With eight lanes, the core of both steps is a Fourier transform of length 8, the function `dft()`.
The functions that move a block from or to the arrays of the passes transpose it on the way. They
use the 8x8 transposes of the backend (`load_transpose8()` and `store_transpose8()` in
`simd/pf_ops.h`).
*/

#ifndef PFFFT_FFT_STEPS_CPLX_BLOCK8_HPP
#define PFFFT_FFT_STEPS_CPLX_BLOCK8_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../layout.hpp"
#include "../math_constants.hpp"
#include "cplx_block.hpp"

namespace {

/// One block for a layout with eight lanes. After `load()` or finalize, the vectors `r3` and `i3`
/// have the real and the imaginary parts for s = 3, and so on (`cplx_block.hpp`).
///
/// Each vector has a name of its own, because Clang keeps an array of vectors on the stack.
template <class Backend> struct CplxBlock<Layout<Backend, 8>>
{
  using L      = Layout<Backend, 8>;
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  Reg r0, r1, r2, r3, r4, r5, r6, r7;
  Reg i0, i1, i2, i3, i4, i5, i6, i7;

  /// Loads the next eight elements of the output of the passes, and does finalize.
  /// @tparam Cursor  the type of the cursor. Only `CplxSteps::ArrayCursor` is possible: transforms
  ///                 with eight lanes are not split, so the elements follow each other in an array.
  /// @param cursor   gives the first of the elements. After the call, it is at the next block.
  /// @param e        the twiddles of the block
  template <class Cursor> ALWAYS_INLINE(void) load_finalized(Cursor& cursor, const Vec* e)
  {
    load_transposed_array(cursor.get());
    cursor.advance(8);
    finalize(e);
  }

  /**
  Stores the block as eight elements for the passes, one after the other. This is the last part of
  preprocess.

  @tparam Way  how to store the vectors
  @param out   the first element: a vector of real parts, then a vector of imaginary parts

  `BlockStore::plain` and `BlockStore::ordered` do the same here. The backend for AVX stores each
  vector in two halves. If GCC can choose the order of the stores, it mixes those of the real parts
  with those of the imaginary parts. Then the stores go back and forth between the cache lines,
  which is slow on Intel's CPUs. So the macro for the real parts keeps the order of its stores
  (docs/tuning.md has the measurements). The macro for the imaginary parts does not: if both kept
  the order, the short transforms would be slower.

  `BlockStore::whole` is for blocks that are loaded again right away. Storing halves of vectors is
  faster, but a load of the whole vector then has to wait until both halves are in the cache. So
  this way transposes the block in registers first, and then stores whole vectors.
  */
  template <BlockStore Way> ALWAYS_INLINE(void) store_transposed(Vec* out) const
  {
    if constexpr (Way == BlockStore::whole) {
      alignas(Ops::stack_align) Vec rows[L::block_vecs];
      CplxBlock                     transposed;
      store(rows);
      transposed.load_transposed_array(rows);
      transposed.store(out);
    } else {
      VSTORE_TRANSPOSE8_IN_ORDER(out, 2, r0, r1, r2, r3, r4, r5, r6, r7);
      VSTORE_TRANSPOSE8(out + 1, 2, i0, i1, i2, i3, i4, i5, i6, i7);
    }
  }

  /// Loads a block in the internal order.
  /// @param in  the block: 16 vectors, `r0`, `i0`, `r1`, `i1` and so on
  ALWAYS_INLINE(void) load(const Vec* in)
  {
    r0 = in[0], i0 = in[1];
    r1 = in[2], i1 = in[3];
    r2 = in[4], i2 = in[5];
    r3 = in[6], i3 = in[7];
    r4 = in[8], i4 = in[9];
    r5 = in[10], i5 = in[11];
    r6 = in[12], i6 = in[13];
    r7 = in[14], i7 = in[15];
  }

  /// Stores the block in the internal order.
  /// @param out  the block: 16 vectors, `r0`, `i0`, `r1`, `i1` and so on
  ALWAYS_INLINE(void) store(Vec* out) const
  {
    out[0] = r0, out[1] = i0;
    out[2] = r1, out[3] = i1;
    out[4] = r2, out[5] = i2;
    out[6] = r3, out[7] = i3;
    out[8] = r4, out[9] = i4;
    out[10] = r5, out[11] = i5;
    out[12] = r6, out[13] = i6;
    out[14] = r7, out[15] = i7;
  }

  /// Prepares the first argument of `load_ordered()`. Here it is the address of the array itself.
  /// If the function returned a struct with the address and `blocks`, GCC would make longer loops.
  /// The second parameter is the number of blocks in the array, which only the version for four
  /// lanes uses.
  /// @param in  a spectrum in the canonical order
  /// @returns `in`
  static ALWAYS_INLINE(const Vec*) ordered_input(const Vec* in, int /* blocks */) { return in; }

  /// Prepares the argument `out` of `store_ordered()`, as `ordered_input()` does for the input.
  /// @param out  the array for a spectrum in the canonical order
  /// @returns `out`
  static ALWAYS_INLINE(Vec*) ordered_output(Vec* out, int /* blocks */) { return out; }

  /// Loads a block from a spectrum in the canonical order.
  /// @param in      the array, from `ordered_input()`
  /// @param k       the number of the block
  /// @param blocks  the number of blocks in the array
  ALWAYS_INLINE(void) load_ordered(const Vec* in, int k, int blocks)
  {
    UNINTERLEAVE2_AT(in, 2 * (k + 0 * blocks), r0, i0);
    UNINTERLEAVE2_AT(in, 2 * (k + 1 * blocks), r1, i1);
    UNINTERLEAVE2_AT(in, 2 * (k + 2 * blocks), r2, i2);
    UNINTERLEAVE2_AT(in, 2 * (k + 3 * blocks), r3, i3);
    UNINTERLEAVE2_AT(in, 2 * (k + 4 * blocks), r4, i4);
    UNINTERLEAVE2_AT(in, 2 * (k + 5 * blocks), r5, i5);
    UNINTERLEAVE2_AT(in, 2 * (k + 6 * blocks), r6, i6);
    UNINTERLEAVE2_AT(in, 2 * (k + 7 * blocks), r7, i7);
  }

  /// Stores one or more neighbouring blocks to a spectrum in the canonical order.
  /// @tparam Count  the number of blocks to store
  /// @param x       the blocks, each as 16 vectors in the internal order
  /// @param out     the array, from `ordered_output()`
  /// @param k       the number of the first block
  /// @param blocks  the number of blocks in the array
  ///
  /// The function stores one block after the other, because each pair of vectors already fills a
  /// cache line, or more.
  template <int Count>
  static ALWAYS_INLINE(void) store_ordered(const Reg (&x)[Count][L::block_vecs], Vec* out, int k,
                                           int blocks)
  {
    for (int j = 0; j < Count; ++j) {
      CplxBlock block;
      block.load(x[j]);
      block.store_ordered_block(out, k + j, blocks);
    }
  }

  /// Does finalize for a block that is loaded and transposed: multiplies by the twiddles, then
  /// computes the forward Fourier transform of length 8.
  /// @param e  the twiddles of the block: the real and the imaginary parts for q = 1, then for q =
  ///           2 and so on. For q = 0, the twiddles are 1.
  ALWAYS_INLINE(void) finalize(const Vec* e)
  {
    VCPLXMUL(r1, i1, e[0], e[1]);
    VCPLXMUL(r2, i2, e[2], e[3]);
    VCPLXMUL(r3, i3, e[4], e[5]);
    VCPLXMUL(r4, i4, e[6], e[7]);
    VCPLXMUL(r5, i5, e[8], e[9]);
    VCPLXMUL(r6, i6, e[10], e[11]);
    VCPLXMUL(r7, i7, e[12], e[13]);
    dft();
  }

  /// Does preprocess: computes the backward Fourier transform of length 8, then multiplies by the
  /// conjugate twiddles. The result is that of the inverse of finalize times 8.
  /// @param e  the twiddles of the block, as for `finalize()`
  ALWAYS_INLINE(void) preprocess(const Vec* e)
  {
    // The backward transform is the forward one with the real and the imaginary parts exchanged.
    exchange();
    dft();
    exchange();
    VCPLXMULCONJ(r1, i1, e[0], e[1]);
    VCPLXMULCONJ(r2, i2, e[2], e[3]);
    VCPLXMULCONJ(r3, i3, e[4], e[5]);
    VCPLXMULCONJ(r4, i4, e[6], e[7]);
    VCPLXMULCONJ(r5, i5, e[8], e[9]);
    VCPLXMULCONJ(r6, i6, e[10], e[11]);
    VCPLXMULCONJ(r7, i7, e[12], e[13]);
  }

private:
  /// Loads eight elements that follow each other in an array, and transposes the block: the inverse
  /// of `store_transposed()`.
  /// @param in  the first element
  ALWAYS_INLINE(void) load_transposed_array(const Vec* in)
  {
    VLOAD_TRANSPOSE8(in, 2, r0, r1, r2, r3, r4, r5, r6, r7);
    VLOAD_TRANSPOSE8(in + 1, 2, i0, i1, i2, i3, i4, i5, i6, i7);
  }

  /// `store_ordered()` for this block alone.
  /// @param out     the array
  /// @param k       the number of this block
  /// @param blocks  the number of blocks in the array
  ALWAYS_INLINE(void) store_ordered_block(Vec* out, int k, int blocks) const
  {
    INTERLEAVE2_AT(r0, i0, out, 2 * (k + 0 * blocks));
    INTERLEAVE2_AT(r1, i1, out, 2 * (k + 1 * blocks));
    INTERLEAVE2_AT(r2, i2, out, 2 * (k + 2 * blocks));
    INTERLEAVE2_AT(r3, i3, out, 2 * (k + 3 * blocks));
    INTERLEAVE2_AT(r4, i4, out, 2 * (k + 4 * blocks));
    INTERLEAVE2_AT(r5, i5, out, 2 * (k + 5 * blocks));
    INTERLEAVE2_AT(r6, i6, out, 2 * (k + 6 * blocks));
    INTERLEAVE2_AT(r7, i7, out, 2 * (k + 7 * blocks));
  }

  /// Exchanges the real and the imaginary parts of the block.
  ALWAYS_INLINE(void) exchange()
  {
    *this = {i0, i1, i2, i3, i4, i5, i6, i7, r0, r1, r2, r3, r4, r5, r6, r7};
  }

  /// Computes the forward Fourier transform of length 4 of the numbers x0 to x3.
  /// @param x0r, x0i, x1r, x1i, x2r, x2i, x3r, x3i  the real and the imaginary parts of the input
  /// @param y0r, y0i, y1r, y1i, y2r, y2i, y3r, y3i  get the real and the imaginary parts of the
  ///                                                result
  static ALWAYS_INLINE(void) dft4(Reg x0r, Reg x0i, Reg x1r, Reg x1i, Reg x2r, Reg x2i, Reg x3r,
                                  Reg x3i, Reg& y0r, Reg& y0i, Reg& y1r, Reg& y1i, Reg& y2r,
                                  Reg& y2i, Reg& y3r, Reg& y3i)
  {
    const Reg t0r = VADD(x0r, x2r), t0i = VADD(x0i, x2i), t1r = VSUB(x0r, x2r),
              t1i = VSUB(x0i, x2i);
    const Reg t2r = VADD(x1r, x3r), t2i = VADD(x1i, x3i), t3r = VSUB(x1r, x3r),
              t3i = VSUB(x1i, x3i);
    y0r           = VADD(t0r, t2r);
    y0i           = VADD(t0i, t2i);
    y2r           = VSUB(t0r, t2r);
    y2i           = VSUB(t0i, t2i);
    y1r           = VADD(t1r, t3i);
    y1i           = VSUB(t1i, t3r);
    y3r           = VSUB(t1r, t3i);
    y3i           = VADD(t1i, t3r);
  }

  /**
  Computes the forward Fourier transform of length 8 of the numbers z_q = r_q + i*i_q, q = 0 ... 7,
  in place. Then r_s and i_s have the result number s.

  The function computes two transforms of length 4: E of the numbers with an even q, and O of those
  with an odd q. The last step is

      result s   = E_s + w^s * O_s
      result s+4 = E_s - w^s * O_s        s = 0 ... 3,   w = exp(-i*pi/4)

  For s = 1 and s = 3, w^s contains the factor 1/sqrt(2). The product with this factor is fused with
  the addition of E_s into one FMA instruction, which rounds once instead of twice. If the products
  were computed separately, the transforms with eight lanes would be less accurate than those with
  four lanes at some lengths (docs/accuracy.md, "Eight lanes").
  */
  ALWAYS_INLINE(void) dft()
  {
    const Reg h = LD_PS1(Scalar(M_SQRT1_2));
    Reg       er0, ei0, er1, ei1, er2, ei2, er3, ei3, or0, oi0, or1, oi1, or2, oi2, or3, oi3;
    dft4(r0, i0, r2, i2, r4, i4, r6, i6, er0, ei0, er1, ei1, er2, ei2, er3, ei3);
    dft4(r1, i1, r3, i3, r5, i5, r7, i7, or0, oi0, or1, oi1, or2, oi2, or3, oi3);
    r0 = VADD(er0, or0);
    i0 = VADD(ei0, oi0);
    r4 = VSUB(er0, or0);
    i4 = VSUB(ei0, oi0);
    // s = 1, O = a + ib:   w * O = (a + ib)(1 - i)/sqrt(2) = h(a + b) + ih(b - a)
    const Reg a1 = VADD(or1, oi1), b1 = VSUB(oi1, or1);
    r1 = VMADD(a1, h, er1);
    i1 = VMADD(b1, h, ei1);
    r5 = VNMADD(a1, h, er1);
    i5 = VNMADD(b1, h, ei1);
    // s = 2:   w^2 * O = (a + ib)(-i) = b - ia
    r2 = VADD(er2, oi2);
    i2 = VSUB(ei2, or2);
    r6 = VSUB(er2, oi2);
    i6 = VADD(ei2, or2);
    // s = 3:   w^3 * O = (a + ib)(-1 - i)/sqrt(2) = h(b - a) - ih(a + b)
    const Reg a3 = VSUB(oi3, or3), b3 = VADD(or3, oi3);
    r3 = VMADD(a3, h, er3);
    i3 = VNMADD(b3, h, ei3);
    r7 = VNMADD(a3, h, er3);
    i7 = VMADD(b3, h, ei3);
  }
};

}  // namespace

#endif  // PFFFT_FFT_STEPS_CPLX_BLOCK8_HPP
