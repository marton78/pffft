/* The steps between the passes of a complex transform and its output: cplx_finalize after the
   passes of the forward transform, cplx_preprocess before those of the backward one. The ordered
   transforms have versions of the two that are fused with zreorder. The last step of the split
   complex transforms is here too (split_cplx_last...).

   Contract: The input and the output are different arrays. Only cplx_preprocess works in place too.
   A fused function computes what its steps compute one after the other.

   Needs: the layout (layout.hpp), PreprocessBlock (preprocess_block.hpp), CplxBlock8
   (cplx_block8.hpp), SplitPos (split.hpp), Plan (passes.hpp), the macros of pair_access.hpp.

   License: see pffft_priv_impl.hpp. */

namespace {
/* The steps of the complex transforms. The fused functions save a sweep over the data: they reorder
   each block right after its finalize step, or right before its preprocess step.

   Short: the steps for the short transforms, which load the vectors right after a step stores them.
   Four places store them in another way then, with the same result. */
template <class L, bool Short = false> struct CplxSteps
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;

  static constexpr int lanes          = L::lanes;
  static constexpr int block_vecs     = L::block_vecs;
  static constexpr int block_twiddles = L::block_twiddles;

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

  /* The complex finalize. The cursor gives the elements of the blocks. An iteration takes Step
     blocks (more than one only with reorder). With reorder it is fused with zreorder forward:
     element 4k + q goes to pair k + q * blocks, so there are four output streams. */
  template <int Step, class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_loop(Cursor& cursor, int blocks, Vec* out, const Vec* e,
                                                bool reorder)
  {
    assert(Step == 1 || reorder);
    /* one pointer per stream: GCC stores in pairs through them, but not through
       out + 2 * (q * blocks + k) */
    Vec *out0 = out, *out1 = out + 2 * blocks, *out2 = out + 4 * blocks, *out3 = out + 6 * blocks;
    for (int k = 0; k < blocks; k += Step) {
      Reg x[Step][8];
      for (int s = 0; s < Step; ++s)
        cplx_finalize_block(cursor, e + block_twiddles * (k + s), x[s]);
      if (reorder) {
        for (int s = 0; s < Step; ++s) INTERLEAVE2_TO(x[s][0], x[s][1], out0 + 2 * (k + s));
        for (int s = 0; s < Step; ++s) INTERLEAVE2_TO(x[s][2], x[s][3], out1 + 2 * (k + s));
        for (int s = 0; s < Step; ++s) INTERLEAVE2_TO(x[s][4], x[s][5], out2 + 2 * (k + s));
        for (int s = 0; s < Step; ++s) INTERLEAVE2_TO(x[s][6], x[s][7], out3 + 2 * (k + s));
      } else {
        Vec* block = out + block_vecs * k;
        if constexpr (Short) {
          /* GCC would make a memcpy of the loop. Its loads are wider than the stores before them,
             so they would have to wait. */
          block[0] = x[0][0];
          block[1] = x[0][1];
          block[2] = x[0][2];
          block[3] = x[0][3];
          block[4] = x[0][4];
          block[5] = x[0][5];
          block[6] = x[0][6];
          block[7] = x[0][7];
        } else {
          for (int j = 0; j < 8; ++j) block[j] = x[0][j];
        }
      }
    }
  }

  /* cplx_finalize_loop with the right number of blocks per step. lines (PF_LINES): with reorder and
     16-byte vectors it is two, so that each of the four streams gets a whole 64-byte line (4
     vectors) at a time rather than half of one. */
  template <class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_elements(Cursor& cursor, int blocks, Vec* out,
                                                    const Vec* e, bool reorder, bool lines)
  {
    if (reorder && lines && sizeof(Vec) == 16 && blocks % 2 == 0)
      cplx_finalize_loop<2>(cursor, blocks, out, e, true);
    else cplx_finalize_loop<1>(cursor, blocks, out, e, reorder);
  }

  /* the step of the complex transforms after the forward passes: for each block of
     lanes x lanes complex numbers the twiddles and a DFT of length lanes */
  static ALWAYS_INLINE(void) cplx_finalize_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const int blocks = Ncvec / lanes;
    assert(in != out);
    if constexpr (lanes == 4) {
      ArrayCursor cursor{in};
      cplx_finalize_elements(cursor, blocks, out, e, false, false);
    } else { /* eight lanes */
      for (int k = 0; k < blocks; ++k) {
        CplxBlock8<L> block;
        block.load_transposed(in + block_vecs * k);
        block.finalize(e + block_twiddles * k);
        block.store(out + block_vecs * k);
      }
    }
  }
  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_finalize(int Ncvec, const Vec* in, Vec* out,
                                                         const Vec* e)
  {
    cplx_finalize_body(Ncvec, in, out, e);
  }

  /* cplx_finalize, then zreorder forward: element lanes*k+q + s*Ncvec to pair
     k + s*blocks (stream s). lines: see cplx_finalize_elements. With eight lanes
     each stream gets a pair of 32- or 64-byte vectors per block. */
  static ALWAYS_INLINE(void) cplx_finalize_reorder_body(int Ncvec, const Vec* in, Vec* out,
                                                        const Vec* e, [[maybe_unused]] bool lines)
  {
    const int blocks = Ncvec / lanes;
    assert(in != out);
    if constexpr (lanes == 4) {
      ArrayCursor cursor{in};
      cplx_finalize_elements(cursor, blocks, out, e, true, lines);
    } else { /* eight lanes */
      for (int k = 0; k < blocks; ++k) {
        CplxBlock8<L> block;
        block.load_transposed(in + block_vecs * k);
        block.finalize(e + block_twiddles * k);
        block.store_ordered(out, k, blocks);
      }
    }
  }
  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_finalize_reorder(int Ncvec, const Vec* in, Vec* out,
                                                                 const Vec* e, bool lines)
  {
    cplx_finalize_reorder_body(Ncvec, in, out, e, lines);
  }

  /* The inverse of cplx_finalize, but the results are larger by the factor `lanes`. It runs before
     the backward passes. In place too: it loads a whole block before it stores the block. */
  static ALWAYS_INLINE(void) cplx_preprocess_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    const int blocks = Ncvec / lanes;
    for (int k = 0; k < blocks; ++k) {
      if constexpr (lanes == 4) {
        PreprocessBlock<L> block;
        block.load(in + block_vecs * k);
        block.preprocess(e + block_twiddles * k);
        block.store(out + block_vecs * k);
      } else { /* eight lanes */
        CplxBlock8<L> block;
        block.load(in + block_vecs * k);
        block.preprocess(e + block_twiddles * k);
        if constexpr (Short) block.store_transposed_whole(out + block_vecs * k);
        else block.store_transposed(out + block_vecs * k);
      }
    }
  }
  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                           const Vec* e)
  {
    cplx_preprocess_body(Ncvec, in, out, e);
  }

  /* zreorder backward, then cplx_preprocess */
  static ALWAYS_INLINE(void) cplx_reorder_preprocess_body(int Ncvec, const Vec* in, Vec* out,
                                                          const Vec* e)
  {
    const int blocks = Ncvec / lanes;
    assert(in != out);
    if constexpr (lanes == 4) {
      const Vec *in0 = in, *in1 = in + 2 * blocks, *in2 = in + 4 * blocks, *in3 = in + 6 * blocks;
      for (int k = 0; k < blocks; ++k) {
        PreprocessBlock<L> block;
        UNINTERLEAVE2_FROM(in0 + 2 * k, block.r0, block.i0);
        UNINTERLEAVE2_FROM(in1 + 2 * k, block.r1, block.i1);
        UNINTERLEAVE2_FROM(in2 + 2 * k, block.r2, block.i2);
        UNINTERLEAVE2_FROM(in3 + 2 * k, block.r3, block.i3);
        block.preprocess(e + block_twiddles * k);
        block.store(out + block_vecs * k, !Short);
      }
    } else { /* eight lanes */
      for (int k = 0; k < blocks; ++k) {
        CplxBlock8<L> block;
        block.load_ordered(in, k, blocks);
        block.preprocess(e + block_twiddles * k);
        if constexpr (Short) block.store_transposed_whole(out + block_vecs * k);
        else block.store_transposed(out + block_vecs * k);
      }
    }
  }
  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_reorder_preprocess(int Ncvec, const Vec* in,
                                                                   Vec* out, const Vec* e)
  {
    cplx_reorder_preprocess_body(Ncvec, in, out, e);
  }

  /* The last step of a split complex transform (Transform::split_cplx): the interleave of its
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
