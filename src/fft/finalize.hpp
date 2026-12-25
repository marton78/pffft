/* The step between the passes and the unordered output: cplx_finalize and real_finalize after
   the passes of the forward transform, cplx_preprocess and real_preprocess before those of the
   backward one.

   Contract: The input and the output are different arrays.

   Needs: Fft, finalize_blocks.hpp, M_SQRT2 and M_SQRT1_2 (sizes.hpp). finalize_reorder.hpp uses
   the macros defined here too, and undefines them.

   License: see pffft_priv_impl.hpp. */

/*
  The 8x8 blocks of the complex finalize and preprocess with eight
  lanes, each shared by its two loops (cplx_finalize and
  cplx_finalize_reorder, cplx_preprocess and cplx_reorder_preprocess).
  Macros on the caller's named vectors r0..r7 and i0..i7, as the 4x4 blocks
  are: with arrays of vectors (and functions that took them), Clang kept
  the block on the stack, 66 to 100 stack accesses per block.

  DFT8_FWD: the forward DFT of length 8 of z_l = r_l + i i_l, in place, in
  natural order; with r and i swapped, the backward one. Two DFTs of length
  4 (even and odd inputs), then the odd ones times w^s, w = exp(-i pi/4), in
  the last butterflies: the products by 1/sqrt(2) are fused into them, one
  rounding fewer (on its own, the product made the eight-lane transforms
  3 to 5% less accurate than the four-lane ones at some lengths).
*/
#define DFT4_FWD_(x0r, x0i, x1r, x1i, x2r, x2i, x3r, x3i, y0r, y0i, y1r, y1i, y2r, y2i, y3r, y3i) \
  {                                                                                               \
    Reg t0r = VADD(x0r, x2r), t0i = VADD(x0i, x2i), t1r = VSUB(x0r, x2r), t1i = VSUB(x0i, x2i);   \
    Reg t2r = VADD(x1r, x3r), t2i = VADD(x1i, x3i), t3r = VSUB(x1r, x3r), t3i = VSUB(x1i, x3i);   \
    y0r = VADD(t0r, t2r);                                                                         \
    y0i = VADD(t0i, t2i);                                                                         \
    y2r = VSUB(t0r, t2r);                                                                         \
    y2i = VSUB(t0i, t2i);                                                                         \
    y1r = VADD(t1r, t3i);                                                                         \
    y1i = VSUB(t1i, t3r);                                                                         \
    y3r = VSUB(t1r, t3i);                                                                         \
    y3i = VADD(t1i, t3r);                                                                         \
  }
#define DFT8_FWD(r0, r1, r2, r3, r4, r5, r6, r7, i0, i1, i2, i3, i4, i5, i6, i7)                \
  {                                                                                             \
    const Reg h_ = LD_PS1((Scalar) M_SQRT1_2);                                                  \
    Reg er0, ei0, er1, ei1, er2, ei2, er3, ei3, or0, oi0, or1, oi1, or2, oi2, or3, oi3, a_, b_; \
    DFT4_FWD_(r0, i0, r2, i2, r4, i4, r6, i6, er0, ei0, er1, ei1, er2, ei2, er3, ei3)           \
    DFT4_FWD_(r1, i1, r3, i3, r5, i5, r7, i7, or0, oi0, or1, oi1, or2, oi2, or3, oi3)           \
    r0 = VADD(er0, or0);                                                                        \
    i0 = VADD(ei0, oi0);                                                                        \
    r4 = VSUB(er0, or0);                                                                        \
    i4 = VSUB(ei0, oi0);                                                                        \
    /* s = 1: (a + ib)(1 - i)/sqrt(2) = h(a + b) + ih(b - a) */                                 \
    a_ = VADD(or1, oi1);                                                                        \
    b_ = VSUB(oi1, or1);                                                                        \
    r1 = VMADD(a_, h_, er1);                                                                    \
    i1 = VMADD(b_, h_, ei1);                                                                    \
    r5 = VMSUB(a_, h_, er1);                                                                    \
    i5 = VMSUB(b_, h_, ei1);                                                                    \
    /* s = 2: (a + ib)(-i) = b - ia */                                                          \
    r2 = VADD(er2, oi2);                                                                        \
    i2 = VSUB(ei2, or2);                                                                        \
    r6 = VSUB(er2, oi2);                                                                        \
    i6 = VADD(ei2, or2);                                                                        \
    /* s = 3: (a + ib)(-1 - i)/sqrt(2) = h(b - a) - ih(a + b) */                                \
    a_ = VSUB(oi3, or3);                                                                        \
    b_ = VADD(or3, oi3);                                                                        \
    r3 = VMADD(a_, h_, er3);                                                                    \
    i3 = VMSUB(b_, h_, ei3);                                                                    \
    r7 = VMSUB(a_, h_, er3);                                                                    \
    i7 = VMADD(b_, h_, ei3);                                                                    \
  }
/* the vectors of a block, for M(s), s = 0..7 */
#define EACH8_(M) M(0) M(1) M(2) M(3) M(4) M(5) M(6) M(7)
/* CPLX_FINALIZE_8X8: the 8x8 block of the 16 vectors at in (re and im of
   elements 8k..8k+7 of the passes' output, lane m the m-th of the 8
   transforms of length Ncvec) with its 14 twiddles at w; afterwards r_s, i_s
   hold elements 8k+q + s*Ncvec in lane q */
#define CPLX_FINALIZE_8X8(in, w)                                 \
  VLOAD_TRANSPOSE8((in), 2, r0, r1, r2, r3, r4, r5, r6, r7);     \
  VLOAD_TRANSPOSE8((in) + 1, 2, i0, i1, i2, i3, i4, i5, i6, i7); \
  VCPLXMUL(r1, i1, (w)[0], (w)[1]);                              \
  VCPLXMUL(r2, i2, (w)[2], (w)[3]);                              \
  VCPLXMUL(r3, i3, (w)[4], (w)[5]);                              \
  VCPLXMUL(r4, i4, (w)[6], (w)[7]);                              \
  VCPLXMUL(r5, i5, (w)[8], (w)[9]);                              \
  VCPLXMUL(r6, i6, (w)[10], (w)[11]);                            \
  VCPLXMUL(r7, i7, (w)[12], (w)[13]);                            \
  DFT8_FWD(r0, r1, r2, r3, r4, r5, r6, r7, i0, i1, i2, i3, i4, i5, i6, i7)
/* CPLX_PREPROCESS_8X8: its inverse up to the factor 8, from r0..i7, with the
   block's 14 twiddles at w, into the 16 vectors at out */
#define CPLX_PREPROCESS_8X8(w, out)                                        \
  DFT8_FWD(i0, i1, i2, i3, i4, i5, i6, i7, r0, r1, r2, r3, r4, r5, r6, r7) \
  VCPLXMULCONJ(r1, i1, (w)[0], (w)[1]);                                    \
  VCPLXMULCONJ(r2, i2, (w)[2], (w)[3]);                                    \
  VCPLXMULCONJ(r3, i3, (w)[4], (w)[5]);                                    \
  VCPLXMULCONJ(r4, i4, (w)[6], (w)[7]);                                    \
  VCPLXMULCONJ(r5, i5, (w)[8], (w)[9]);                                    \
  VCPLXMULCONJ(r6, i6, (w)[10], (w)[11]);                                  \
  VCPLXMULCONJ(r7, i7, (w)[12], (w)[13]);                                  \
  VSTORE_TRANSPOSE8((out), 2, r0, r1, r2, r3, r4, r5, r6, r7);             \
  VSTORE_TRANSPOSE8((out) + 1, 2, i0, i1, i2, i3, i4, i5, i6, i7)
#define BLOCK8_VARS_ Reg r0, i0, r1, i1, r2, i2, r3, i3, r4, i4, r5, i5, r6, i6, r7, i7
/* r_s, i_s to out[2s], out[2s+1] */
#define STORE8_(s)                \
  out[16 * k + 2 * s]     = r##s; \
  out[16 * k + 2 * s + 1] = i##s;
#define LOAD8_(s)            \
  r##s = in[16 * k + 2 * s]; \
  i##s = in[16 * k + 2 * s + 1];

/* the step of the complex transforms after the forward passes: dk blocks of
   lanes x lanes complex numbers, twiddles and a DFT of length lanes each */
template <class L>
void Fft<L>::cplx_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e)
{
  const int dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  if constexpr (lanes == 4) {
    ArrayCursor cursor{in};
    cplx_finalize_elements(cursor, dk, out, e, 0, 0);
  } else { /* eight lanes */
    for (int k = 0; k < dk; ++k) {
      BLOCK8_VARS_;
      CPLX_FINALIZE_8X8(in + 16 * k, e + 14 * k);
      EACH8_(STORE8_)
    }
  }
}

/* its inverse, before the backward passes */
template <class L>
void Fft<L>::cplx_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
{
  const int dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  for (int k = 0; k < dk; ++k) {
    if constexpr (lanes == 4) {
      Reg r0 = in[8 * k + 0], i0 = in[8 * k + 1], r1 = in[8 * k + 2], i1 = in[8 * k + 3];
      Reg r2 = in[8 * k + 4], i2 = in[8 * k + 5], r3 = in[8 * k + 6], i3 = in[8 * k + 7];
      Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
      CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e[k * 6 + 0], e[k * 6 + 1], e[k * 6 + 2],
                          e[k * 6 + 3], e[k * 6 + 4], e[k * 6 + 5]);
      out[8 * k + 0] = r0;
      out[8 * k + 1] = i0;
      out[8 * k + 2] = r1;
      out[8 * k + 3] = i1;
      out[8 * k + 4] = r2;
      out[8 * k + 5] = i2;
      out[8 * k + 6] = r3;
      out[8 * k + 7] = i3;
    } else { /* eight lanes */
      BLOCK8_VARS_;
      EACH8_(LOAD8_)
      CPLX_PREPROCESS_8X8(e + 14 * k, out + 16 * k);
    }
  }
}

/* A 4x4 block of the real finalize. Its input is r0, i0 and the six vectors at rest, which follow
   them in the array: block 0 has no r0 and i0 there. */
template <class L>
void Fft<L>::real_finalize_4x4(Reg r0, Reg i0, const Vec* rest, const Vec* e, Vec* out)
{
  Reg r1 = rest[0], i1 = rest[1], r2 = rest[2], i2 = rest[3], r3 = rest[4], i3 = rest[5];
  VTRANSPOSE4(r0, r1, r2, r3);
  VTRANSPOSE4(i0, i1, i2, i3);

  /*
    transformation for each column is:

    [1   1   1   1   0   0   0   0]   [r0]
    [1   0  -1   0   0  -1   0   1]   [r1]
    [1   0  -1   0   0   1   0  -1]   [r2]
    [1  -1   1  -1   0   0   0   0]   [r3]
    [0   0   0   0   1   1   1   1] * [i0]
    [0  -1   0   1  -1   0   1   0]   [i1]
    [0  -1   0   1   1   0  -1   0]   [i2]
    [0   0   0   0  -1   1  -1   1]   [i3]
  */

  VCPLXMUL(r1, i1, e[0], e[1]);
  VCPLXMUL(r2, i2, e[2], e[3]);
  VCPLXMUL(r3, i3, e[4], e[5]);

  Reg sr0 = VADD(r0, r2), dr0 = VSUB(r0, r2);
  Reg sr1 = VADD(r1, r3), dr1 = VSUB(r3, r1);
  Reg si0 = VADD(i0, i2), di0 = VSUB(i0, i2);
  Reg si1 = VADD(i1, i3), di1 = VSUB(i3, i1);

  r0 = VADD(sr0, sr1);
  r3 = VSUB(sr0, sr1);
  i0 = VADD(si0, si1);
  i3 = VSUB(si1, si0);
  r1 = VADD(dr0, di1);
  r2 = VSUB(dr0, di1);
  i1 = VSUB(dr1, di0);
  i2 = VADD(dr1, di0);

  out[0] = r0;
  out[1] = i0;
  out[2] = r1;
  out[3] = i1;
  out[4] = r2;
  out[5] = i2;
  out[6] = r3;
  out[7] = i3;
}

/* Block k >= 1 of the real finalize, to the eight vectors at out. The passes leave the coefficients
   in the order f0r f1r f1i f2r f2i ... f(n-1)r f(n-1)i f(n)r, so the block starts one vector before
   in + 8 * k. k is a size_t: with an int, GCC makes the loop of real_finalize_reorder_lines
   longer. */
template <class L>
void Fft<L>::real_finalize_block(size_t k, const Vec* in, const Vec* e, Vec* out)
{
  const Vec* block = in + (8 * k - 1);
  real_finalize_4x4(block[0], block[1], block + 2, e + 6 * k, out);
}

/* Block 0 of the real finalize, to the eight vectors at out. Lane 0 of the block comes from cr and
   ci, the first and the last input vector, with s = 1/sqrt(2):

                       [cr0 cr1 cr2 cr3 ci0 ci1 ci2 ci3]

    [xr0 = X(0)      ] [1   1   1   1   0   0   0   0]
    [xr1 = Re X(N/8) ] [0   0   0   0   1   s   0  -s]
    [xr2 = Re X(N/4) ] [1   0  -1   0   0   0   0   0]
    [xr3 = Re X(3N/8)] [0   0   0   0   1  -s   0   s]
    [xi0 = X(N/2)    ] [1  -1   1  -1   0   0   0   0]
    [xi1 = Im X(N/8) ] [0   0   0   0   0  -s  -1  -s]
    [xi2 = Im X(N/4) ] [0  -1   0   1   0   0   0   0]
    [xi3 = Im X(3N/8)] [0   0   0   0   0  -s   1  -s]

   X(k) is coefficient k of the real transform of length N. X(0) and the
   Nyquist coefficient X(N/2) are real, so they share one complex element: xi0
   holds X(N/2), not an imaginary part.

   The scalars go into the vectors in registers (VSET_LANE0). With a store of
   each scalar into the vector in memory, a load of the vector would follow,
   which store forwarding cannot serve: a stall of 10 to 15 cycles each. */
template <class L>
void Fft<L>::real_finalize_first_block(int Ncvec, const Vec* in, const Vec* e, Vec* out)
{
  static const Scalar s = (Scalar) (M_SQRT1_2);
  Union               cr, ci;
  cr.v = in[0];
  ci.v = in[Ncvec * 2 - 1];
  Reg o[8];
  real_finalize_4x4(VZERO(), VZERO(), in + 1, e, o);

  const Scalar xr0 = (cr.f[0] + cr.f[2]) + (cr.f[1] + cr.f[3]);
  const Scalar xi0 = (cr.f[0] + cr.f[2]) - (cr.f[1] + cr.f[3]);
  const Scalar xr2 = (cr.f[0] - cr.f[2]);
  const Scalar xi2 = (cr.f[3] - cr.f[1]);
  const Scalar xr1 = ci.f[0] + s * (ci.f[1] - ci.f[3]);
  const Scalar xi1 = -ci.f[2] - s * (ci.f[1] + ci.f[3]);
  const Scalar xr3 = ci.f[0] - s * (ci.f[1] - ci.f[3]);
  const Scalar xi3 = ci.f[2] - s * (ci.f[1] + ci.f[3]);

  out[0] = VSET_LANE0(o[0], xr0);
  out[1] = VSET_LANE0(o[1], xi0);
  out[2] = VSET_LANE0(o[2], xr1);
  out[3] = VSET_LANE0(o[3], xi1);
  out[4] = VSET_LANE0(o[4], xr2);
  out[5] = VSET_LANE0(o[5], xi2);
  out[6] = VSET_LANE0(o[6], xr3);
  out[7] = VSET_LANE0(o[7], xi3);
}

template <class L>
void Fft<L>::real_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e)
{
  const int dk = Ncvec / lanes; /* number of 4x4 matrix blocks */
  assert(in != out);
  real_finalize_first_block(Ncvec, in, e, out);
  for (int k = 1; k < dk; ++k) real_finalize_block(k, in, e, out + 8 * k);
}

/* A 4x4 block of the real preprocess. first: block 0 has no r0 and i0, so only the six vectors
   after them go to out. */
template <class L>
void Fft<L>::real_preprocess_4x4(const Vec* in, const Vec* e, Vec* out, bool first)
{
  /*
    transformation for each column is:

    [1   1   1   1   0   0   0   0]   [r0]
    [1   0   0  -1   0  -1  -1   0]   [r1]
    [1  -1  -1   1   0   0   0   0]   [r2]
    [1   0   0  -1   0   1   1   0]   [r3]
    [0   0   0   0   1  -1   1  -1] * [i0]
    [0  -1   1   0   1   0   0   1]   [i1]
    [0   0   0   0   1   1  -1  -1]   [i2]
    [0   1  -1   0   1   0   0   1]   [i3]
  */

  Reg sr0 = VADD(in[0], in[6]), dr0 = VSUB(in[0], in[6]);
  Reg sr1 = VADD(in[2], in[4]), dr1 = VSUB(in[2], in[4]);
  Reg si0 = VADD(in[1], in[7]), di0 = VSUB(in[1], in[7]);
  Reg si1 = VADD(in[3], in[5]), di1 = VSUB(in[3], in[5]);

  Reg r0 = VADD(sr0, sr1), r2 = VSUB(sr0, sr1);
  Reg r1 = VSUB(dr0, si1), r3 = VADD(dr0, si1);
  Reg i0 = VSUB(di0, di1), i2 = VADD(di0, di1);
  Reg i1 = VSUB(si0, dr1), i3 = VADD(si0, dr1);

  VCPLXMULCONJ(r1, i1, e[0], e[1]);
  VCPLXMULCONJ(r2, i2, e[2], e[3]);
  VCPLXMULCONJ(r3, i3, e[4], e[5]);

  VTRANSPOSE4(r0, r1, r2, r3);
  VTRANSPOSE4(i0, i1, i2, i3);

  if (!first) {
    *out++ = r0;
    *out++ = i0;
  }
  out[0] = r1;
  out[1] = i1;
  out[2] = r2;
  out[3] = i2;
  out[4] = r3;
  out[5] = i3;
}

/* The coefficients X(q*N/8), q = 0..4, for real_preprocess_edges: lane 0 of the eight vectors of
   block 0, before that block is preprocessed. Xr[0] = X(0) and Xi[0] = X(N/2), both real; Xr[q] and
   Xi[q] are the real and the imaginary part of X(q*N/8) for q = 1..3. */
template <class L>
void Fft<L>::real_preprocess_lane0(const Vec* block0, Scalar* Xr, Scalar* Xi)
{
  for (int q = 0; q < 4; ++q) {
    Xr[q] = ((const Scalar*) block0)[8 * q];
    Xi[q] = ((const Scalar*) block0)[8 * q + 4];
  }
}

/* The first and the last vector of the output of the real preprocess, cr and ci, with s = sqrt(2):

          [Xr0 Xr1 Xr2 Xr3 Xi0 Xi1 Xi2 Xi3]

    [cr0] [1   0   2   0   1   0   0   0]
    [cr1] [1   0   0   0  -1   0  -2   0]
    [cr2] [1   0  -2   0   1   0   0   0]
    [cr3] [1   0   0   0  -1   0   2   0]
    [ci0] [0   2   0   2   0   0   0   0]
    [ci1] [0   s   0  -s   0  -s   0  -s]
    [ci2] [0   0   0   0   0  -2   0   2]
    [ci3] [0  -s   0   s   0  -s   0  -s] */
template <class L>
void Fft<L>::real_preprocess_edges(const Scalar* Xr, const Scalar* Xi, int Ncvec, Vec* out)
{
  static const Scalar s = (Scalar) M_SQRT2;

  Scalar* cr = (Scalar*) out;
  cr[0]      = (Xr[0] + Xi[0]) + 2 * Xr[2];
  cr[1]      = (Xr[0] - Xi[0]) - 2 * Xi[2];
  cr[2]      = (Xr[0] + Xi[0]) - 2 * Xr[2];
  cr[3]      = (Xr[0] - Xi[0]) + 2 * Xi[2];
  Scalar* ci = (Scalar*) (out + (2 * Ncvec - 1));
  ci[0]      = 2 * (Xr[1] + Xr[3]);
  ci[1]      = s * (Xr[1] - Xr[3]) - s * (Xi[1] + Xi[3]);
  ci[2]      = 2 * (Xi[3] - Xi[1]);
  ci[3]      = -s * (Xr[1] - Xr[3]) - s * (Xi[1] + Xi[3]);
}

/* Block k >= 1 of the real preprocess, from the eight vectors at in. It starts one vector before
   out + 8 * k, as in real_finalize_block. */
template <class L>
void Fft<L>::real_preprocess_block(size_t k, const Vec* in, const Vec* e, Vec* out)
{
  real_preprocess_4x4(in, e + 6 * k, out + (8 * k - 1), false);
}

template <class L>
void Fft<L>::real_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
{
  const int dk = Ncvec / lanes; /* number of 4x4 matrix blocks */
  assert(in != out);
  Scalar Xr[4], Xi[4];
  real_preprocess_lane0(in, Xr, Xi);
  real_preprocess_4x4(in, e, out + 1, true);
  for (int k = 1; k < dk; ++k) real_preprocess_block(k, in + 8 * k, e, out);
  real_preprocess_edges(Xr, Xi, Ncvec, out);
}

#undef STORE8_
#undef LOAD8_
