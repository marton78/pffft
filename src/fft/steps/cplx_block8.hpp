// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The block of cplx_block.hpp for eight lanes.
//
// Contract: see cplx_block.hpp.

#ifndef PFFFT_FFT_STEPS_CPLX_BLOCK8_HPP
#define PFFFT_FFT_STEPS_CPLX_BLOCK8_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../layout.hpp"
#include "../math_constants.hpp"
#include "cplx_block.hpp"

namespace {

// Each vector has a name, because Clang keeps an array of vectors on the stack.
template <class Backend> struct CplxBlock<Layout<Backend, 8>>
{
  using L      = Layout<Backend, 8>;
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  Reg r0, r1, r2, r3, r4, r5, r6, r7;
  Reg i0, i1, i2, i3, i4, i5, i6, i7;

  // The cursor's array has its elements one after the other: with eight lanes, there are no split
  // transforms.
  template <class Cursor> ALWAYS_INLINE(void) load_finalized(Cursor& cursor, const Vec* e)
  {
    load_transposed_array(cursor.get());
    cursor.advance(8);
    finalize(e);
  }

  // BlockStore::plain, ::ordered: the stores of the real parts keep their order. GCC would mix them
  // with the stores of the imaginary parts and go back and forth between the cache lines, which is
  // slow on Intel's cores. With both parts in order, the short transforms are slower.
  //
  // BlockStore::whole: in the other ways, some backends write halves of vectors. That is faster,
  // but not if the vectors are loaded right after: a load has to wait until both halves are in the
  // cache.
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

  // The pointer to the array itself. With a struct that has blocks too, GCC makes longer loops.
  static ALWAYS_INLINE(const Vec*) ordered_input(const Vec* in, int /* blocks */) { return in; }

  static ALWAYS_INLINE(Vec*) ordered_output(Vec* out, int /* blocks */) { return out; }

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

  template <int Count>
  static ALWAYS_INLINE(void) store_ordered(const Reg (&x)[Count][L::block_vecs], Vec* out, int k,
                                           int blocks)
  {
    // One block after the other: a pair of vectors fills a cache line, or more.
    for (int j = 0; j < Count; ++j) {
      CplxBlock block;
      block.load(x[j]);
      block.store_ordered_block(out, k + j, blocks);
    }
  }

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

  ALWAYS_INLINE(void) preprocess(const Vec* e)
  {
    // The backward DFT is the forward one with the real and the imaginary parts exchanged.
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
  // The inverse of store_transposed
  ALWAYS_INLINE(void) load_transposed_array(const Vec* in)
  {
    VLOAD_TRANSPOSE8(in, 2, r0, r1, r2, r3, r4, r5, r6, r7);
    VLOAD_TRANSPOSE8(in + 1, 2, i0, i1, i2, i3, i4, i5, i6, i7);
  }

  // store_ordered for this block, which is block k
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

  ALWAYS_INLINE(void) exchange()
  {
    *this = {i0, i1, i2, i3, i4, i5, i6, i7, r0, r1, r2, r3, r4, r5, r6, r7};
  }

  // The forward DFT of length 4 of x_l = xlr + i xli into y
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

  // The forward DFT of length 8 of z_l = r_l + i i_l, in place, in natural order: two DFTs of
  // length 4, of the even and of the odd z_l. Then the last butterflies, with the odd ones times
  // w^s, w = exp(-i pi/4). The products by 1/sqrt(2) are fused into them, which is one rounding
  // fewer. With products of their own, the eight-lane transforms are less accurate than the
  // four-lane ones at some lengths (docs/accuracy.md).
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
    // s = 1: (a + ib)(1 - i)/sqrt(2) = h(a + b) + ih(b - a)
    const Reg a1 = VADD(or1, oi1), b1 = VSUB(oi1, or1);
    r1 = VMADD(a1, h, er1);
    i1 = VMADD(b1, h, ei1);
    r5 = VNMADD(a1, h, er1);
    i5 = VNMADD(b1, h, ei1);
    // s = 2: (a + ib)(-i) = b - ia
    r2 = VADD(er2, oi2);
    i2 = VSUB(ei2, or2);
    r6 = VSUB(er2, oi2);
    i6 = VADD(ei2, or2);
    // s = 3: (a + ib)(-1 - i)/sqrt(2) = h(b - a) - ih(a + b)
    const Reg a3 = VSUB(oi3, or3), b3 = VADD(or3, oi3);
    r3 = VMADD(a3, h, er3);
    i3 = VNMADD(b3, h, ei3);
    r7 = VNMADD(a3, h, er3);
    i7 = VMADD(b3, h, ei3);
  }
};

}  // namespace

#endif  // PFFFT_FFT_STEPS_CPLX_BLOCK8_HPP
