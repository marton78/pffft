/* The step between the passes and the unordered output: cplx_finalize and real_finalize after
   the passes of the forward transform, cplx_preprocess and real_preprocess before those of the
   backward one.

   Contract: The input and the output are different arrays. A block of lanes x lanes complex
   numbers is read before it is written.

   Needs: Fft, finalize_blocks.hpp. finalize_reorder.hpp uses the macros defined here too, and
   undefines them.

   License: see pffft_priv_impl.hpp. */

/*
  The 8x8 blocks of the complex finalize and preprocess of the eight-lane
  copy, each shared by its two loops (cplx_finalize and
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
  int k, dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  for (k = 0; k < dk; ++k) {
    if constexpr (lanes == 4) {
      Reg r0, i0, r1, i1, r2, i2, r3, i3;
      Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
      r0 = in[8 * k + 0];
      i0 = in[8 * k + 1];
      r1 = in[8 * k + 2];
      i1 = in[8 * k + 3];
      r2 = in[8 * k + 4];
      i2 = in[8 * k + 5];
      r3 = in[8 * k + 6];
      i3 = in[8 * k + 7];
      CPLX_FINALIZE_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e, k, r0, i0, r1, i1, r2, i2, r3, i3);

      *out++ = r0;
      *out++ = i0;
      *out++ = r1;
      *out++ = i1;
      *out++ = r2;
      *out++ = i2;
      *out++ = r3;
      *out++ = i3;
    } else { /* eight lanes */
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
  int k, dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  for (k = 0; k < dk; ++k) {
    if constexpr (lanes == 4) {
      Reg r0, i0, r1, i1, r2, i2, r3, i3;
      Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
      r0 = in[8 * k + 0];
      i0 = in[8 * k + 1];
      r1 = in[8 * k + 2];
      i1 = in[8 * k + 3];
      r2 = in[8 * k + 4];
      i2 = in[8 * k + 5];
      r3 = in[8 * k + 6];
      i3 = in[8 * k + 7];
      CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e[k * 6 + 0], e[k * 6 + 1], e[k * 6 + 2],
                          e[k * 6 + 3], e[k * 6 + 4], e[k * 6 + 5]);
      *out++ = r0;
      *out++ = i0;
      *out++ = r1;
      *out++ = i1;
      *out++ = r2;
      *out++ = i2;
      *out++ = r3;
      *out++ = i3;
    } else { /* eight lanes */
      BLOCK8_VARS_;
      EACH8_(LOAD8_)
      CPLX_PREPROCESS_8X8(e + 14 * k, out + 16 * k);
    }
  }
}

template <class L>
void Fft<L>::real_finalize_4x4(const Vec* in0, const Vec* in1, const Vec* in, const Vec* e,
                               Vec* out)
{
  Reg r0, i0, r1, i1, r2, i2, r3, i3;
  Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  r0 = *in0;
  i0 = *in1;
  r1 = *in++;
  i1 = *in++;
  r2 = *in++;
  i2 = *in++;
  r3 = *in++;
  i3 = *in++;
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

  /* cerr << "matrix initial, before e , REAL:\n 1: " << r0 << "\n 1: " << r1 << "\n 1: " << r2 <<
   * "\n 1: " << r3 << "\n"; */
  /* cerr << "matrix initial, before e, IMAG :\n 1: " << i0 << "\n 1: " << i1 << "\n 1: " << i2 <<
   * "\n 1: " << i3 << "\n"; */

  VCPLXMUL(r1, i1, e[0], e[1]);
  VCPLXMUL(r2, i2, e[2], e[3]);
  VCPLXMUL(r3, i3, e[4], e[5]);

  /* cerr << "matrix initial, real part:\n 1: " << r0 << "\n 1: " << r1 << "\n 1: " << r2 << "\n 1:
   * " << r3 << "\n"; */
  /* cerr << "matrix initial, imag part:\n 1: " << i0 << "\n 1: " << i1 << "\n 1: " << i2 << "\n 1:
   * " << i3 << "\n"; */

  sr0 = VADD(r0, r2);
  dr0 = VSUB(r0, r2);
  sr1 = VADD(r1, r3);
  dr1 = VSUB(r3, r1);
  si0 = VADD(i0, i2);
  di0 = VSUB(i0, i2);
  si1 = VADD(i1, i3);
  di1 = VSUB(i3, i1);

  r0 = VADD(sr0, sr1);
  r3 = VSUB(sr0, sr1);
  i0 = VADD(si0, si1);
  i3 = VSUB(si1, si0);
  r1 = VADD(dr0, di1);
  r2 = VSUB(dr0, di1);
  i1 = VSUB(dr1, di0);
  i2 = VADD(dr1, di0);

  *out++ = r0;
  *out++ = i0;
  *out++ = r1;
  *out++ = i1;
  *out++ = r2;
  *out++ = i2;
  *out++ = r3;
  *out++ = i3;
}

/* the 8 scalars of block 0 of the real finalize (real_finalize and
   real_finalize_reorder), from cr and ci, the first and the last input
   vector, with s = 1/sqrt(2), in the caller's xr0 .. xi3:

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

   SET(j, x) puts x into lane 0 of output vector j: through memory in
   real_finalize (REAL_FINALIZE_SET_MEM, which writes the caller's
   uout), in registers in real_finalize_reorder (REAL_FINALIZE_SET_REG, which
   sets the caller's o[]; see there why). A macro for the reason and with
   the rules given in butterflies.hpp: an always-inline function that
   returned the 8 scalars made real_finalize_reorder longer (clang for
   x86-64 with SSE, with more stack accesses, and with AVX-512). */
#define REAL_FINALIZE_EDGE(SET)                    \
  xr0 = (cr.f[0] + cr.f[2]) + (cr.f[1] + cr.f[3]); \
  SET(0, xr0);                                     \
  xi0 = (cr.f[0] + cr.f[2]) - (cr.f[1] + cr.f[3]); \
  SET(1, xi0);                                     \
  xr2 = (cr.f[0] - cr.f[2]);                       \
  SET(4, xr2);                                     \
  xi2 = (cr.f[3] - cr.f[1]);                       \
  SET(5, xi2);                                     \
  xr1 = ci.f[0] + s * (ci.f[1] - ci.f[3]);         \
  SET(2, xr1);                                     \
  xi1 = -ci.f[2] - s * (ci.f[1] + ci.f[3]);        \
  SET(3, xi1);                                     \
  xr3 = ci.f[0] - s * (ci.f[1] - ci.f[3]);         \
  SET(6, xr3);                                     \
  xi3 = ci.f[2] - s * (ci.f[1] + ci.f[3]);         \
  SET(7, xi3)
#define REAL_FINALIZE_SET_MEM(j, x) uout[j].f[0] = x
#define REAL_FINALIZE_SET_REG(j, x) o[j] = VSET_LANE0(o[j], x)

template <class L>
void Fft<L>::real_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e)
{
  int k, dk = Ncvec / lanes; /* number of 4x4 matrix blocks */
  /* fftpack order is f0r f1r f1i f2r f2i ... f(n-1)r f(n-1)i f(n)r */

  Union               cr, ci, *uout = (Union*) out;
  Reg                 save = in[7], zero = VZERO();
  Scalar              xr0, xi0, xr1, xi1, xr2, xi2, xr3, xi3;
  static const Scalar s = (Scalar) (M_SQRT1_2);

  cr.v = in[0];
  ci.v = in[Ncvec * 2 - 1];
  assert(in != out);
  real_finalize_4x4(&zero, &zero, in + 1, e, out);

  REAL_FINALIZE_EDGE(REAL_FINALIZE_SET_MEM);

  for (k = 1; k < dk; ++k) {
    Reg save_next = in[8 * k + 7];
    real_finalize_4x4(&save, &in[8 * k + 0], in + 8 * k + 1, e + k * 6, out + k * 8);
    save = save_next;
  }
}

template <class L>
void Fft<L>::real_preprocess_4x4(const Vec* in, const Vec* e, Vec* out, int first)
{
  Reg r0 = in[0], i0 = in[1], r1 = in[2], i1 = in[3], r2 = in[4], i2 = in[5], r3 = in[6],
      i3 = in[7];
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

  Reg sr0 = VADD(r0, r3), dr0 = VSUB(r0, r3);
  Reg sr1 = VADD(r1, r2), dr1 = VSUB(r1, r2);
  Reg si0 = VADD(i0, i3), di0 = VSUB(i0, i3);
  Reg si1 = VADD(i1, i2), di1 = VSUB(i1, i2);

  r0 = VADD(sr0, sr1);
  r2 = VSUB(sr0, sr1);
  r1 = VSUB(dr0, si1);
  r3 = VADD(dr0, si1);
  i0 = VSUB(di0, di1);
  i2 = VADD(di0, di1);
  i1 = VSUB(si0, dr1);
  i3 = VADD(si0, dr1);

  VCPLXMULCONJ(r1, i1, e[0], e[1]);
  VCPLXMULCONJ(r2, i2, e[2], e[3]);
  VCPLXMULCONJ(r3, i3, e[4], e[5]);

  VTRANSPOSE4(r0, r1, r2, r3);
  VTRANSPOSE4(i0, i1, i2, i3);

  if (!first) {
    *out++ = r0;
    *out++ = i0;
  }
  *out++ = r1;
  *out++ = i1;
  *out++ = r2;
  *out++ = i2;
  *out++ = r3;
  *out++ = i3;
}

/* the edges of the real preprocess (real_preprocess and
   real_reorder_preprocess), in the caller's Xr, Xi (Union) and scalars
   cr0 .. ci3. REAL_PREPROCESS_GATHER: lane 0 of vectors 2q and 2q+1 of
   block 0, src, before it is preprocessed, for q = 0..3.
   REAL_PREPROCESS_EDGE: from those, with s = sqrt(2), the 4 lanes of the
   first output vector (cr0..cr3) and of the last (ci0..ci3), uout[0] and
   uout[2*Ncvec-1]. The columns are the values that REAL_FINALIZE_EDGE writes:
   Xr0 = X(0), Xi0 = X(N/2), and Xrq and Xiq are the real and the imaginary part
   of X(q*N/8) for q = 1..3.

          [Xr0 Xr1 Xr2 Xr3 Xi0 Xi1 Xi2 Xi3]

    [cr0] [1   0   2   0   1   0   0   0]
    [cr1] [1   0   0   0  -1   0  -2   0]
    [cr2] [1   0  -2   0   1   0   0   0]
    [cr3] [1   0   0   0  -1   0   2   0]
    [ci0] [0   2   0   2   0   0   0   0]
    [ci1] [0   s   0  -s   0  -s   0  -s]
    [ci2] [0   0   0   0   0  -2   0   2]
    [ci3] [0  -s   0   s   0  -s   0  -s]

   Macros for the reason and with the rules given in butterflies.hpp: as
   always-inline functions they gave gcc for x86-64 longer entry code, with
   more stack accesses. */
#define REAL_PREPROCESS_GATHER(src, q) \
  Xr.f[q] = ((Scalar*) src)[8 * q];    \
  Xi.f[q] = ((Scalar*) src)[8 * q + 4]
#define REAL_PREPROCESS_EDGE(uout, Ncvec)                                        \
  cr0                      = (Xr.f[0] + Xi.f[0]) + 2 * Xr.f[2];                  \
  uout[0].f[0]             = cr0;                                                \
  cr1                      = (Xr.f[0] - Xi.f[0]) - 2 * Xi.f[2];                  \
  uout[0].f[1]             = cr1;                                                \
  cr2                      = (Xr.f[0] + Xi.f[0]) - 2 * Xr.f[2];                  \
  uout[0].f[2]             = cr2;                                                \
  cr3                      = (Xr.f[0] - Xi.f[0]) + 2 * Xi.f[2];                  \
  uout[0].f[3]             = cr3;                                                \
  ci0                      = 2 * (Xr.f[1] + Xr.f[3]);                            \
  uout[2 * Ncvec - 1].f[0] = ci0;                                                \
  ci1                      = s * (Xr.f[1] - Xr.f[3]) - s * (Xi.f[1] + Xi.f[3]);  \
  uout[2 * Ncvec - 1].f[1] = ci1;                                                \
  ci2                      = 2 * (Xi.f[3] - Xi.f[1]);                            \
  uout[2 * Ncvec - 1].f[2] = ci2;                                                \
  ci3                      = -s * (Xr.f[1] - Xr.f[3]) - s * (Xi.f[1] + Xi.f[3]); \
  uout[2 * Ncvec - 1].f[3] = ci3

template <class L>
void Fft<L>::real_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
{
  int k, dk = Ncvec / lanes; /* number of 4x4 matrix blocks */
  /* fftpack order is f0r f1r f1i f2r f2i ... f(n-1)r f(n-1)i f(n)r */

  Union               Xr, Xi, *uout = (Union*) out;
  Scalar              cr0, ci0, cr1, ci1, cr2, ci2, cr3, ci3;
  static const Scalar s = (Scalar) M_SQRT2;
  assert(in != out);
  for (k = 0; k < 4; ++k) {
    REAL_PREPROCESS_GATHER(in, k);
  }

  real_preprocess_4x4(in, e, out + 1, 1); /* will write only 6 values */

  for (k = 1; k < dk; ++k) {
    real_preprocess_4x4(in + 8 * k, e + k * 6, out - 1 + k * 8, 0);
  }

  REAL_PREPROCESS_EDGE(uout, Ncvec);
}

#undef STORE8_
#undef LOAD8_
#undef REAL_FINALIZE_SET_MEM
