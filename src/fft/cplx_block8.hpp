/* The 8x8 block of the steps between the passes of a complex transform and its output, for eight
   lanes.

   Contract: A block belongs to a layout with eight lanes. preprocess is the inverse of finalize,
   times 8.

   Needs: the layout (layout.hpp), M_SQRT1_2 (sizes.hpp). steps_complex.hpp uses the block.

   License: see pffft_priv_impl.hpp. */

namespace {
/* The 64 complex numbers of a block: the real parts in the vectors r0..r7, the imaginary ones in
   i0..i7. The step after the forward passes is finalize: 14 vectors of twiddles, and a DFT of
   length 8 in each lane. The step before the backward passes is preprocess.

   Each vector has a name, because Clang keeps an array of vectors on the stack. */
template <class L> struct CplxBlock8
{
  static_assert(L::lanes == 8);

  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;

  Reg r0, r1, r2, r3, r4, r5, r6, r7;
  Reg i0, i1, i2, i3, i4, i5, i6, i7;

  /* The passes compute 8 transforms at a time, transform m in lane m. Block k has their elements
     8k .. 8k+7, at `in`. load_transposed takes them, so that r_s and i_s have the elements of
     transform s. */
  ALWAYS_INLINE(void) load_transposed(const Vec* in)
  {
    VLOAD_TRANSPOSE8(in, 2, r0, r1, r2, r3, r4, r5, r6, r7);
    VLOAD_TRANSPOSE8(in + 1, 2, i0, i1, i2, i3, i4, i5, i6, i7);
  }
  /* The inverse, for the input of the backward passes. The stores of the real parts keep their
     order. GCC would mix them with the stores of the imaginary parts and go back and forth between
     the cache lines, which is slow on Intel's cores. With both parts in order, the short transforms
     are slower. */
  ALWAYS_INLINE(void) store_transposed(Vec* out) const
  {
    VSTORE_TRANSPOSE8_IN_ORDER(out, 2, r0, r1, r2, r3, r4, r5, r6, r7);
    VSTORE_TRANSPOSE8(out + 1, 2, i0, i1, i2, i3, i4, i5, i6, i7);
  }
  /* The same, but each store writes a whole vector. Some backends write halves in
     store_transposed(). That is faster, but not if the vectors are loaded right after: a load has
     to wait until both halves are in the cache. */
  ALWAYS_INLINE(void) store_transposed_whole(Vec* out) const
  {
    alignas(Ops::stack_align) Vec rows[L::block_vecs];
    CplxBlock8                    transposed;
    store(rows);
    transposed.load_transposed(rows);
    transposed.store(out);
  }

  /* The other side of the steps: r_s and i_s have the elements 8k .. 8k+7 plus s * Ncvec of the
     whole transform. In the order of an unordered transform, they follow each other: */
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

  /* In the order of an ordered transform, r_s and i_s are interleaved, in the pair k + s * blocks.
     blocks is the number of blocks of the transform. */
  ALWAYS_INLINE(void) load_ordered(const Vec* in, int k, int blocks)
  {
    UNINTERLEAVE2(in[2 * (k + 0 * blocks)], in[2 * (k + 0 * blocks) + 1], r0, i0);
    UNINTERLEAVE2(in[2 * (k + 1 * blocks)], in[2 * (k + 1 * blocks) + 1], r1, i1);
    UNINTERLEAVE2(in[2 * (k + 2 * blocks)], in[2 * (k + 2 * blocks) + 1], r2, i2);
    UNINTERLEAVE2(in[2 * (k + 3 * blocks)], in[2 * (k + 3 * blocks) + 1], r3, i3);
    UNINTERLEAVE2(in[2 * (k + 4 * blocks)], in[2 * (k + 4 * blocks) + 1], r4, i4);
    UNINTERLEAVE2(in[2 * (k + 5 * blocks)], in[2 * (k + 5 * blocks) + 1], r5, i5);
    UNINTERLEAVE2(in[2 * (k + 6 * blocks)], in[2 * (k + 6 * blocks) + 1], r6, i6);
    UNINTERLEAVE2(in[2 * (k + 7 * blocks)], in[2 * (k + 7 * blocks) + 1], r7, i7);
  }
  ALWAYS_INLINE(void) store_ordered(Vec* out, int k, int blocks) const
  {
    INTERLEAVE2(r0, i0, out[2 * (k + 0 * blocks)], out[2 * (k + 0 * blocks) + 1]);
    INTERLEAVE2(r1, i1, out[2 * (k + 1 * blocks)], out[2 * (k + 1 * blocks) + 1]);
    INTERLEAVE2(r2, i2, out[2 * (k + 2 * blocks)], out[2 * (k + 2 * blocks) + 1]);
    INTERLEAVE2(r3, i3, out[2 * (k + 3 * blocks)], out[2 * (k + 3 * blocks) + 1]);
    INTERLEAVE2(r4, i4, out[2 * (k + 4 * blocks)], out[2 * (k + 4 * blocks) + 1]);
    INTERLEAVE2(r5, i5, out[2 * (k + 5 * blocks)], out[2 * (k + 5 * blocks) + 1]);
    INTERLEAVE2(r6, i6, out[2 * (k + 6 * blocks)], out[2 * (k + 6 * blocks) + 1]);
    INTERLEAVE2(r7, i7, out[2 * (k + 7 * blocks)], out[2 * (k + 7 * blocks) + 1]);
  }

  /* the twiddles, then the forward DFT */
  ALWAYS_INLINE(void) finalize(const Vec* w)
  {
    VCPLXMUL(r1, i1, w[0], w[1]);
    VCPLXMUL(r2, i2, w[2], w[3]);
    VCPLXMUL(r3, i3, w[4], w[5]);
    VCPLXMUL(r4, i4, w[6], w[7]);
    VCPLXMUL(r5, i5, w[8], w[9]);
    VCPLXMUL(r6, i6, w[10], w[11]);
    VCPLXMUL(r7, i7, w[12], w[13]);
    dft();
  }
  /* the inverse of finalize, times 8 */
  ALWAYS_INLINE(void) preprocess(const Vec* w)
  {
    /* The backward DFT is the forward one with the real and the imaginary parts exchanged. */
    exchange();
    dft();
    exchange();
    VCPLXMULCONJ(r1, i1, w[0], w[1]);
    VCPLXMULCONJ(r2, i2, w[2], w[3]);
    VCPLXMULCONJ(r3, i3, w[4], w[5]);
    VCPLXMULCONJ(r4, i4, w[6], w[7]);
    VCPLXMULCONJ(r5, i5, w[8], w[9]);
    VCPLXMULCONJ(r6, i6, w[10], w[11]);
    VCPLXMULCONJ(r7, i7, w[12], w[13]);
  }

private:
  ALWAYS_INLINE(void) exchange()
  {
    *this = {i0, i1, i2, i3, i4, i5, i6, i7, r0, r1, r2, r3, r4, r5, r6, r7};
  }

  /* The forward DFT of length 4 of x_l = xlr + i xli into y */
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

  /* The forward DFT of length 8 of z_l = r_l + i i_l, in place, in natural order: two DFTs of
     length 4, of the even and of the odd z_l. Then the last butterflies, with the odd ones times
     w^s, w = exp(-i pi/4). The products by 1/sqrt(2) are fused into them, which is one rounding
     fewer. With products of their own, the eight-lane transforms are less accurate than the
     four-lane ones at some lengths (docs/accuracy.md). */
  ALWAYS_INLINE(void) dft()
  {
    const Reg h = LD_PS1((Scalar) M_SQRT1_2);
    Reg       er0, ei0, er1, ei1, er2, ei2, er3, ei3, or0, oi0, or1, oi1, or2, oi2, or3, oi3;
    dft4(r0, i0, r2, i2, r4, i4, r6, i6, er0, ei0, er1, ei1, er2, ei2, er3, ei3);
    dft4(r1, i1, r3, i3, r5, i5, r7, i7, or0, oi0, or1, oi1, or2, oi2, or3, oi3);
    r0 = VADD(er0, or0);
    i0 = VADD(ei0, oi0);
    r4 = VSUB(er0, or0);
    i4 = VSUB(ei0, oi0);
    /* s = 1: (a + ib)(1 - i)/sqrt(2) = h(a + b) + ih(b - a) */
    const Reg a1 = VADD(or1, oi1), b1 = VSUB(oi1, or1);
    r1 = VMADD(a1, h, er1);
    i1 = VMADD(b1, h, ei1);
    r5 = VNMADD(a1, h, er1);
    i5 = VNMADD(b1, h, ei1);
    /* s = 2: (a + ib)(-i) = b - ia */
    r2 = VADD(er2, oi2);
    i2 = VSUB(ei2, or2);
    r6 = VSUB(er2, oi2);
    i6 = VADD(ei2, or2);
    /* s = 3: (a + ib)(-1 - i)/sqrt(2) = h(b - a) - ih(a + b) */
    const Reg a3 = VSUB(oi3, or3), b3 = VADD(or3, oi3);
    r3 = VMADD(a3, h, er3);
    i3 = VNMADD(b3, h, ei3);
    r7 = VNMADD(a3, h, er3);
    i7 = VMADD(b3, h, ei3);
  }
};
} /* namespace */
