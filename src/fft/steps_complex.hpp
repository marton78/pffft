/* The steps between the passes of a complex transform and its output: cplx_finalize after the
   passes of the forward transform, cplx_preprocess before those of the backward one. The ordered
   transforms have versions of the two that are fused with zreorder. The last step of the split
   complex transforms is here too (split_cplx_last...).

   Contract: The input and the output are different arrays. A fused function computes what its steps
   compute one after the other.

   Needs: the layout (pffft_layout.hpp), PreprocessBlock (preprocess_block.hpp), SplitPos
   (split.hpp), Plan (passes.hpp), the macros of reorder.hpp, M_SQRT1_2 (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

/*
  The 8x8 blocks of the complex finalize and preprocess with eight
  lanes, each shared by its two loops (cplx_finalize and
  cplx_finalize_reorder, cplx_preprocess and cplx_reorder_preprocess).
  They are macros on the caller's named vectors r0..r7 and i0..i7. With
  arrays of vectors, and functions that took them, Clang kept the block on
  the stack: 66 to 100 stack accesses per block.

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
    r5 = VNMADD(a_, h_, er1);                                                                   \
    i5 = VNMADD(b_, h_, ei1);                                                                   \
    /* s = 2: (a + ib)(-i) = b - ia */                                                          \
    r2 = VADD(er2, oi2);                                                                        \
    i2 = VSUB(ei2, or2);                                                                        \
    r6 = VSUB(er2, oi2);                                                                        \
    i6 = VADD(ei2, or2);                                                                        \
    /* s = 3: (a + ib)(-1 - i)/sqrt(2) = h(b - a) - ih(a + b) */                                \
    a_ = VSUB(oi3, or3);                                                                        \
    b_ = VADD(or3, oi3);                                                                        \
    r3 = VMADD(a_, h_, er3);                                                                    \
    i3 = VNMADD(b_, h_, ei3);                                                                   \
    r7 = VNMADD(a_, h_, er3);                                                                   \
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
/* the same for the streams of the canonical order: r_s, i_s to and from pair k + s*dk */
#define INTERLEAVE8_(s)   INTERLEAVE2(r##s, i##s, out[2 * (k + s * dk)], out[2 * (k + s * dk) + 1]);
#define UNINTERLEAVE8_(s) UNINTERLEAVE2(in[2 * (k + s * dk)], in[2 * (k + s * dk) + 1], r##s, i##s);

namespace {

/* The steps of the complex transforms. The fused functions save a sweep over the data: they reorder
   each block right after its finalize step, or right before its preprocess step. */
template <class L> struct CplxSteps
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;

  static constexpr int lanes = L::lanes;

  /* Three cursors over the elements of a complex transform, in the order of the elements. get()
     gives the two vectors of the current element, advance() goes to the next one. */
  /* the elements one after the other in an array */
  struct ArrayCursor
  {
    const Vec* src;

    ALWAYS_INLINE(const Vec*) get() const { return src; }
    ALWAYS_INLINE(void)       advance() { src += 2; }
  };
  /* The elements in p blocks of M, as one level of a split transform leaves them. Element K is
     element K / p of block K % p. src points to the current element, which is in block j. */
  struct BlockCursor
  {
    const Vec* src;
    int        p, M;
    int        j = 0;

    ALWAYS_INLINE(const Vec*) get() const { return src; }
    ALWAYS_INLINE(void)       advance()
    {
      if (++j < p) src += 2 * (size_t) M;
      else {
        /* from the last block back to the first one, to its next element */
        j    = 0;
        src -= 2 * ((size_t) (p - 1) * M - 1);
      }
    }
  };
  /* the elements in the leaf blocks of a composed split transform */
  struct LeafCursor
  {
    const Vec* src;
    SplitPos&  pos;

    ALWAYS_INLINE(const Vec*) get() const { return src + 2 * pos.off; }
    ALWAYS_INLINE(void)       advance() { pos.next(); }
  };

  /* A 4x4 block of the complex finalize, with its six twiddles e. The cursor gives its four
     elements and ends at the next block. Element q of the block goes to x[2q], x[2q+1]. After the
     transposition and the twiddles, each column is the forward DFT of length 4:

        [1   1   1   1   0   0   0   0]   [r0]
        [1   0  -1   0   0   1   0  -1]   [r1]
        [1  -1   1  -1   0   0   0   0]   [r2]
        [1   0  -1   0   0  -1   0   1]   [r3]
        [0   0   0   0   1   1   1   1] * [i0]
        [0  -1   0   1   1   0  -1   0]   [i1]
        [0   0   0   0   1  -1   1  -1]   [i2]
        [0   1   0  -1   1   0  -1   0]   [i3] */
  template <class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_block(Cursor& cursor, const Vec* e, Vec* x)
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
    Reg sr0 = VADD(r[0], r[2]), dr0 = VSUB(r[0], r[2]);
    Reg sr1 = VADD(r[1], r[3]), dr1 = VSUB(r[1], r[3]);
    Reg si0 = VADD(i[0], i[2]), di0 = VSUB(i[0], i[2]);
    Reg si1 = VADD(i[1], i[3]), di1 = VSUB(i[1], i[3]);
    x[0] = VADD(sr0, sr1);
    x[1] = VADD(si0, si1);
    x[2] = VADD(dr0, di1);
    x[3] = VSUB(di0, dr1);
    x[4] = VSUB(sr0, sr1);
    x[5] = VSUB(si0, si1);
    x[6] = VSUB(dr0, di1);
    x[7] = VADD(di0, dr1);
  }

  /* The complex finalize of dk blocks, whose elements the cursor gives, in steps of Blocks blocks
     (more than one only with reorder). With reorder it is fused with zreorder forward: element 4k +
     q goes to pair k + q * dk, so there are four output streams. */
  template <int Blocks, class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_loop(Cursor& cursor, int dk, Vec* out, const Vec* e,
                                                bool reorder)
  {
    assert(Blocks == 1 || reorder);
    /* one pointer per stream: GCC stores in pairs through them, but not through
       out + 2 * (q * dk + k) */
    Vec *out0 = out, *out1 = out + 2 * dk, *out2 = out + 4 * dk, *out3 = out + 6 * dk;
    for (int k = 0; k < dk; k += Blocks) {
      Reg x[Blocks][8];
      for (int s = 0; s < Blocks; ++s) cplx_finalize_block(cursor, e + 6 * (k + s), x[s]);
      if (reorder) {
        for (int s = 0; s < Blocks; ++s) INTERLEAVE2_TO(x[s][0], x[s][1], out0 + 2 * (k + s));
        for (int s = 0; s < Blocks; ++s) INTERLEAVE2_TO(x[s][2], x[s][3], out1 + 2 * (k + s));
        for (int s = 0; s < Blocks; ++s) INTERLEAVE2_TO(x[s][4], x[s][5], out2 + 2 * (k + s));
        for (int s = 0; s < Blocks; ++s) INTERLEAVE2_TO(x[s][6], x[s][7], out3 + 2 * (k + s));
      } else {
        Vec* block = out + 8 * k;
        for (int j = 0; j < 8; ++j) block[j] = x[0][j];
      }
    }
  }

  /* cplx_finalize_loop with the right number of blocks per step. lines (PF_LINES): with reorder and
     16-byte vectors it is two, so that each of the four streams gets a whole 64-byte line (4
     vectors) at a time rather than half of one. */
  template <class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_elements(Cursor& cursor, int dk, Vec* out, const Vec* e,
                                                    bool reorder, bool lines)
  {
    if (reorder && lines && sizeof(Vec) == 16 && dk % 2 == 0)
      cplx_finalize_loop<2>(cursor, dk, out, e, true);
    else cplx_finalize_loop<1>(cursor, dk, out, e, reorder);
  }

  /* the step of the complex transforms after the forward passes: dk blocks of
     lanes x lanes complex numbers, twiddles and a DFT of length lanes each */
  static NEVER_INLINE(void) cplx_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const int dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
    assert(in != out);
    if constexpr (lanes == 4) {
      ArrayCursor cursor{in};
      cplx_finalize_elements(cursor, dk, out, e, false, false);
    } else { /* eight lanes */
      for (int k = 0; k < dk; ++k) {
        BLOCK8_VARS_;
        CPLX_FINALIZE_8X8(in + 16 * k, e + 14 * k);
        EACH8_(STORE8_)
      }
    }
  }

  /* cplx_finalize, then zreorder forward: element lanes*k+q + s*Ncvec to pair
     k + s*dk (stream s). lines: see cplx_finalize_elements. With eight lanes
     each stream gets a pair of 32- or 64-byte vectors per block. */
  static NEVER_INLINE(void) cplx_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                                  [[maybe_unused]] bool lines)
  {
    int dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
    assert(in != out);
    if constexpr (lanes == 4) {
      ArrayCursor cursor{in};
      cplx_finalize_elements(cursor, dk, out, e, true, lines);
    } else { /* eight lanes */
      for (int k = 0; k < dk; ++k) {
        BLOCK8_VARS_;
        CPLX_FINALIZE_8X8(in + 16 * k, e + 14 * k);
        EACH8_(INTERLEAVE8_)
      }
    }
  }

  /* the inverse of cplx_finalize, before the backward passes */
  static NEVER_INLINE(void) cplx_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const int dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
    assert(in != out);
    for (int k = 0; k < dk; ++k) {
      if constexpr (lanes == 4) {
        PreprocessBlock<L> block;
        block.load(in + 8 * k);
        block.preprocess(e + 6 * k);
        block.store(out + 8 * k);
      } else { /* eight lanes */
        BLOCK8_VARS_;
        EACH8_(LOAD8_)
        CPLX_PREPROCESS_8X8(e + 14 * k, out + 16 * k);
      }
    }
  }

  /* zreorder backward, then cplx_preprocess */
  static NEVER_INLINE(void) cplx_reorder_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                    const Vec* e)
  {
    const int dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
    assert(in != out);
    if constexpr (lanes == 4) {
      const Vec *in0 = in, *in1 = in + 2 * dk, *in2 = in + 4 * dk, *in3 = in + 6 * dk;
      for (int k = 0; k < dk; ++k) {
        PreprocessBlock<L> block;
        UNINTERLEAVE2_FROM(in0 + 2 * k, block.r0, block.i0);
        UNINTERLEAVE2_FROM(in1 + 2 * k, block.r1, block.i1);
        UNINTERLEAVE2_FROM(in2 + 2 * k, block.r2, block.i2);
        UNINTERLEAVE2_FROM(in3 + 2 * k, block.r3, block.i3);
        block.preprocess(e + 6 * k);
        block.store(out + 8 * k);
      }
    } else { /* eight lanes */
      for (int k = 0; k < dk; ++k) {
        BLOCK8_VARS_;
        EACH8_(UNINTERLEAVE8_)
        CPLX_PREPROCESS_8X8(e + 14 * k, out + 16 * k);
      }
    }
  }

  /* The last step of a split complex transform (cfft_split_blocks_ps): the interleave of its
     blocks, fused with the step after it. The cursor gives the elements in their final order. That
     step is
     - for a forward transform cplx_finalize, or with reorder cplx_finalize_reorder;
     - for a backward transform the INTERLEAVE2 of the real and the imaginary parts. */
  template <class Cursor>
  static ALWAYS_INLINE(void) split_cplx_last_sweep(Cursor& cursor, int Ncvec, Vec* out,
                                                   const Vec* e, bool backward, bool reorder,
                                                   bool lines)
  {
    if (backward) {
      for (int k = 0; k < Ncvec; ++k) {
        const Vec* element = cursor.get();
        INTERLEAVE2(element[0], element[1], out[2 * k], out[2 * k + 1]);
        cursor.advance();
      }
    } else cplx_finalize_elements(cursor, Ncvec / lanes, out, e, reorder, lines);
  }

  /* split_cplx_last_sweep for the blocks of the top level */
  static NEVER_INLINE(void) split_cplx_last(const Plan& plan, const Vec* src, Vec* out,
                                            const Vec* e, bool backward, bool reorder, bool lines)
  {
    assert(src != out);
    const int   p = plan.first()->ip, M = plan.first()->ido;
    BlockCursor cursor{src, p, M};
    split_cplx_last_sweep(cursor, p * M, out, e, backward, reorder, lines);
  }

  /* The same for the leaf blocks of a composed transform, which has two levels or more */
  static NEVER_INLINE(void) split_cplx_last_composed(const Plan& plan, const Vec* src, Vec* out,
                                                     const Vec* e, bool backward, bool reorder,
                                                     bool lines)
  {
    assert(src != out);
    SplitPos pos;
    pos.init(plan.first(), plan.levels);
    LeafCursor cursor{src, pos};
    split_cplx_last_sweep(cursor, plan.length(), out, e, backward, reorder, lines);
  }
};

} /* namespace */

#undef STORE8_
#undef LOAD8_
#undef INTERLEAVE8_
#undef UNINTERLEAVE8_
#undef BLOCK8_VARS_
#undef EACH8_
#undef CPLX_FINALIZE_8X8
#undef CPLX_PREPROCESS_8X8
#undef DFT8_FWD
#undef DFT4_FWD_
