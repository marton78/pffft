/* The step of finalize.hpp fused with zreorder, for the ordered output. Also the last step of
   the split complex transforms (split_cplx_last...).

   Contract: A function computes what the two steps compute one after the other. The input and
   the output are different arrays.

   Needs: Fft, PreprocessBlock (preprocess_block.hpp), the macros of finalize.hpp, SplitPos
   (fft.hpp), M_SQRT2 and M_SQRT1_2 (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

/*
  The ordered transforms: zreorder fused with the step before it
  (forward) or after it (backward), which saves a sweep over the data. Each
  block of the finalize or preprocess step is reordered right away.
*/

/*
  Pair access (L::load_by_pairs and L::store_by_pairs: AVX double,
  simd/pf_avx_double.h). INTERLEAVE2(a, b, ...) makes the
  pairs [a[j], b[j]], j = 0..3, of which each vector holds two; the stores of
  a reordered stream put each pair at its place on its own, and the loads of
  the backward transforms gather them. Pair q of 4x4 block k goes to (comes
  from) pair 4k + q of a forward stream and pair (4dk - 4k - q) mod 4dk of a
  backward one (dk blocks), which the vector code reaches with VSWAPHL and a
  carry from block to block. A pair is two floats (doubles) of the stream.
  Without L::store_by_pairs the stores take whole vectors (INTERLEAVE2, and
  VSWAPHL on the backward streams), without L::load_by_pairs the loads do.
*/
/* [a[j], b[j]] to pj, j = 0..3 */
template <class L>
void Fft<L>::store_pairs(Reg a, Reg b, Scalar* p0, Scalar* p1, Scalar* p2, Scalar* p3)
{
  Reg lo, hi;
  Ops::pairs(a, b, lo, hi); /* [a0 b0 a2 b2], [a1 b1 a3 b3] */
  Ops::store_pair_lo(p0, lo);
  Ops::store_pair_lo(p1, hi);
  Ops::store_pair_hi(p2, lo);
  Ops::store_pair_hi(p3, hi);
}

/* the inverse: *a = [p0[0] p1[0] p2[0] p3[0]], *b = [p0[1] p1[1] p2[1] p3[1]] */
template <class L>
void Fft<L>::load_pairs(const Scalar* p0, const Scalar* p1, const Scalar* p2, const Scalar* p3,
                        Vec* a, Vec* b)
{
  Reg t0 = Ops::load_pairs(p0, p2), t1 = Ops::load_pairs(p1, p3);
  Ops::pairs(t0, t1, *a, *b);
}

/* INTERLEAVE2(a, b, p[0], p[1]) and UNINTERLEAVE2(p[0], p[1], a, b), by pairs where the backend has
   them. With functions instead of these macros, some loops of GCC get up to 5% longer. */
#define INTERLEAVE2_TO(a, b, p)                                                                  \
  do {                                                                                           \
    if constexpr (L::store_by_pairs)                                                             \
      store_pairs(a, b, (Scalar*) (p), (Scalar*) (p) + 2, (Scalar*) (p) + 4, (Scalar*) (p) + 6); \
    else INTERLEAVE2(a, b, (p)[0], (p)[1]);                                                      \
  } while (0)
#define UNINTERLEAVE2_FROM(p, a, b)                                                     \
  do {                                                                                  \
    if constexpr (L::load_by_pairs)                                                     \
      load_pairs((const Scalar*) (p), (const Scalar*) (p) + 2, (const Scalar*) (p) + 4, \
                 (const Scalar*) (p) + 6, &(a), &(b));                                  \
    else UNINTERLEAVE2((p)[0], (p)[1], a, b);                                           \
  } while (0)

/* A 4x4 block of the complex finalize, with its six twiddles e. The cursor gives its four elements
   and ends at the next block. Element q of the block goes to x[2q], x[2q+1]. After the
   transposition and the twiddles, each column is the forward DFT of length 4:

      [1   1   1   1   0   0   0   0]   [r0]
      [1   0  -1   0   0   1   0  -1]   [r1]
      [1  -1   1  -1   0   0   0   0]   [r2]
      [1   0  -1   0   0  -1   0   1]   [r3]
      [0   0   0   0   1   1   1   1] * [i0]
      [0  -1   0   1   1   0  -1   0]   [i1]
      [0   0   0   0   1  -1   1  -1]   [i2]
      [0   1   0  -1   1   0  -1   0]   [i3] */
template <class L>
template <class Cursor>
void Fft<L>::cplx_finalize_block(Cursor& cursor, const Vec* e, Vec* x)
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
   (more than one only with reorder). With reorder it is fused with zreorder forward: element 4k + q
   goes to pair k + q * dk, so there are four output streams. */
template <class L>
template <int Blocks, class Cursor>
void Fft<L>::cplx_finalize_loop(Cursor& cursor, int dk, Vec* out, const Vec* e, bool reorder)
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
   16-byte vectors it is two, so that each of the four streams gets a whole 64-byte line (4 vectors)
   at a time rather than half of one. */
template <class L>
template <class Cursor>
void Fft<L>::cplx_finalize_elements(Cursor& cursor, int dk, Vec* out, const Vec* e, bool reorder,
                                    bool lines)
{
  if (reorder && lines && sizeof(Vec) == 16 && dk % 2 == 0)
    cplx_finalize_loop<2>(cursor, dk, out, e, true);
  else cplx_finalize_loop<1>(cursor, dk, out, e, reorder);
}

/* cplx_finalize, then zreorder forward: element lanes*k+q + s*Ncvec to pair
   k + s*dk (stream s). lines: see cplx_finalize_elements. With eight lanes
   each stream gets a pair of 32- or 64-byte vectors per block. */
#define INTERLEAVE8_(s)   INTERLEAVE2(r##s, i##s, out[2 * (k + s * dk)], out[2 * (k + s * dk) + 1]);
#define UNINTERLEAVE8_(s) UNINTERLEAVE2(in[2 * (k + s * dk)], in[2 * (k + s * dk) + 1], r##s, i##s);
template <class L>
void Fft<L>::cplx_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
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

/* zreorder backward, then cplx_preprocess */
template <class L>
void Fft<L>::cplx_reorder_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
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
#undef INTERLEAVE8_
#undef UNINTERLEAVE8_
#undef BLOCK8_VARS_
#undef EACH8_
#undef CPLX_FINALIZE_8X8
#undef CPLX_PREPROCESS_8X8
#undef DFT8_FWD
#undef DFT4_FWD_

/*
  The two forward and the two backward streams of real_finalize_reorder without L::store_by_pairs,
  from o[0..7], block 0, which the caller has computed. A backward stream is filled from its end. It
  is shifted by one pair, as zreorder's reversed_copy leaves it: a vector takes a pair of the block
  before, and the first pair of block 0 goes to the other end. So a loop carries for each backward
  stream the next vector to write (carry_c, carry_d) and the last pairs (last_c, last_d), and at the
  end needs the first pairs of block 0 (first_c, first_d).
*/

/* one block per step */
template <class L>
void Fft<L>::real_finalize_reorder_blocks(int dk, const Vec* in, Vec* out, const Vec* e, Vec* o)
{
  Vec *a = out, *b = out + 4 * dk;          /* forward streams */
  Vec *c = out + 4 * dk, *d = out + 8 * dk; /* backward streams, from the end */
  Reg  first_c, last_c, first_d, last_d;
  INTERLEAVE2(o[0], o[1], a[0], a[1]);
  INTERLEAVE2(o[4], o[5], b[0], b[1]);
  INTERLEAVE2(o[2], o[3], first_c, last_c);
  INTERLEAVE2(o[6], o[7], first_d, last_d);
  Reg carry_c = VSWAPHL(first_c, last_c), carry_d = VSWAPHL(first_d, last_d);
  a += 2;
  b += 2;
  for (int k = 1; k < dk; ++k) {
    Reg a0, a1, b0, b1, c0, c1, d0, d1;
    real_finalize_block(k, in, e, o);
    INTERLEAVE2(o[0], o[1], a0, a1);
    INTERLEAVE2(o[4], o[5], b0, b1);
    INTERLEAVE2(o[2], o[3], c0, c1);
    INTERLEAVE2(o[6], o[7], d0, d1);
    a[0]     = a0;
    a[1]     = a1;
    a       += 2;
    b[0]     = b0;
    b[1]     = b1;
    b       += 2;
    c       -= 2;
    c[0]     = VSWAPHL(last_c, c0);
    c[1]     = carry_c;
    d       -= 2;
    d[0]     = VSWAPHL(last_d, d0);
    d[1]     = carry_d;
    carry_c  = VSWAPHL(c0, c1);
    last_c   = c1;
    carry_d  = VSWAPHL(d0, d1);
    last_d   = d1;
  }
  c[-2] = VSWAPHL(last_c, first_c);
  c[-1] = carry_c;
  d[-2] = VSWAPHL(last_d, first_d);
  d[-1] = carry_d;
}

/* Two blocks per step, for PF_LINES with 16-byte vectors and an even dk: each stream gets a whole
   64-byte line at a time. The backward streams lie a vector off the lines, so a step writes the
   carried vector, those of its own block and the first of the next block. */
template <class L>
void Fft<L>::real_finalize_reorder_lines(int dk, const Vec* in, Vec* out, const Vec* e, Vec* o)
{
  Vec *a = out, *b = out + 4 * dk;          /* forward streams */
  Vec *c = out + 4 * dk, *d = out + 8 * dk; /* backward streams, from the end */
  Reg  a0, a1, b0, b1, first_c, last_c, first_d, last_d;
  INTERLEAVE2(o[0], o[1], a0, a1);
  INTERLEAVE2(o[4], o[5], b0, b1);
  INTERLEAVE2(o[2], o[3], first_c, last_c);
  INTERLEAVE2(o[6], o[7], first_d, last_d);
  Reg carry_c = VSWAPHL(first_c, last_c), carry_d = VSWAPHL(first_d, last_d);
  /* the steps take blocks k and k + 1 (k odd), the last one block dk - 1 */
  for (int k = 1; k < dk; k += 2) {
    Reg q[8];
    Reg a2, a3, b2, b3, c0, c1, d0, d1; /* of block k */
    Reg c2, c3, d2, d3;                 /* of block k + 1 */
    real_finalize_block(k, in, e, o);
    INTERLEAVE2(o[0], o[1], a2, a3);
    INTERLEAVE2(o[4], o[5], b2, b3);
    INTERLEAVE2(o[2], o[3], c0, c1);
    INTERLEAVE2(o[6], o[7], d0, d1);
    if (k + 1 < dk) {
      real_finalize_block(k + 1, in, e, q);
      INTERLEAVE2(q[2], q[3], c2, c3);
      INTERLEAVE2(q[6], q[7], d2, d3);
    } else {
      c2 = first_c;
      d2 = first_d;
      c3 = d3 = VZERO(); /* unused */
    }
    a[0]  = a0;
    a[1]  = a1;
    a[2]  = a2;
    a[3]  = a3;
    a    += 4;
    b[0]  = b0;
    b[1]  = b1;
    b[2]  = b2;
    b[3]  = b3;
    b    += 4;
    c    -= 4;
    c[0]  = VSWAPHL(c1, c2);
    c[1]  = VSWAPHL(c0, c1);
    c[2]  = VSWAPHL(last_c, c0);
    c[3]  = carry_c;
    d    -= 4;
    d[0]  = VSWAPHL(d1, d2);
    d[1]  = VSWAPHL(d0, d1);
    d[2]  = VSWAPHL(last_d, d0);
    d[3]  = carry_d;
    if (k + 1 < dk) {
      INTERLEAVE2(q[0], q[1], a0, a1);
      INTERLEAVE2(q[4], q[5], b0, b1);
      carry_c = VSWAPHL(c2, c3);
      last_c  = c3;
      carry_d = VSWAPHL(d2, d3);
      last_d  = d3;
    }
  }
}

/* real_finalize, then zreorder forward. The finalize writes a
   block of 8 vectors o[0..7] per k; the reorder sends o[0..1] and o[4..5]
   forward from out and out + N/2, o[2..3] and o[6..7] backward from out + N/2
   and out + N, as reversed_copy does. lines (PF_LINES): each stream gets a
   whole 64-byte line at a time. */
template <class L>
void Fft<L>::real_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                   [[maybe_unused]] bool lines)
{
  const int dk = Ncvec / lanes; /* number of 4x4 matrix blocks */
  assert(in != out);
  Reg o[8];
  real_finalize_first_block(Ncvec, in, e, o);

  if constexpr (L::store_by_pairs) { /* each stream gets a whole line per block */
    /* the streams of o[0..1], o[2..3], o[4..5], o[6..7]; m scalars each */
    Scalar *A = (Scalar*) out, *C = (Scalar*) (out + 2 * dk), *B = (Scalar*) (out + 4 * dk),
           *D   = (Scalar*) (out + 6 * dk);
    const int m = 8 * dk;
    INTERLEAVE2_TO(o[0], o[1], A);
    INTERLEAVE2_TO(o[4], o[5], B);
    store_pairs(o[2], o[3], C, C + m - 2, C + m - 4, C + m - 6);
    store_pairs(o[6], o[7], D, D + m - 2, D + m - 4, D + m - 6);
    for (int k = 1; k < dk; ++k) {
      Scalar *c = C + m - 8 * k, *d = D + m - 8 * k;
      real_finalize_block(k, in, e, o);
      INTERLEAVE2_TO(o[0], o[1], A + 8 * k);
      INTERLEAVE2_TO(o[4], o[5], B + 8 * k);
      store_pairs(o[2], o[3], c, c - 2, c - 4, c - 6);
      store_pairs(o[6], o[7], d, d - 2, d - 4, d - 6);
    }
  } else {
    if (lines && sizeof(Vec) == 16 && dk % 2 == 0) real_finalize_reorder_lines(dk, in, out, e, o);
    else real_finalize_reorder_blocks(dk, in, out, e, o);
  }
}

/* The last step of a split complex transform (cfft_split_blocks_ps): the interleave of its blocks,
   fused with the step after it. The cursor gives the elements in their final order. That step is
   - for a forward transform cplx_finalize, or with reorder cplx_finalize_reorder;
   - for a backward transform the INTERLEAVE2 of the real and the imaginary parts. */
template <class L>
template <class Cursor>
void Fft<L>::split_cplx_last_sweep(Cursor& cursor, int Ncvec, Vec* out, const Vec* e, bool backward,
                                   bool reorder, bool lines)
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
template <class L>
void Fft<L>::split_cplx_last(const Plan& plan, const Vec* src, Vec* out, const Vec* e,
                             bool backward, bool reorder, bool lines)
{
  assert(src != out);
  const int   p = plan.first()->ip, M = plan.first()->ido;
  BlockCursor cursor{src, p, M};
  split_cplx_last_sweep(cursor, p * M, out, e, backward, reorder, lines);
}

/* The same for the leaf blocks of a composed transform, which has two levels or more */
template <class L>
void Fft<L>::split_cplx_last_composed(const Plan& plan, const Vec* src, Vec* out, const Vec* e,
                                      bool backward, bool reorder, bool lines)
{
  assert(src != out);
  SplitPos pos;
  pos.init(plan.first(), plan.levels);
  LeafCursor cursor{src, pos};
  split_cplx_last_sweep(cursor, plan.first()->ip * plan.first()->ido, out, e, backward, reorder,
                        lines);
}

/* one vector pair of unreversed_copy(dk, in, ...): the pair it writes j-th */
template <class L>
void Fft<L>::unreversed_pair(int j, int dk, const Vec* in, Vec* o0, Vec* o1)
{
  Reg a = in[2 * j], b = in[2 * j + 1], c = in[j == dk - 1 ? 0 : 2 * j + 2];
  Reg h0 = VSWAPHL(b, c), g1 = VSWAPHL(a, b);
  UNINTERLEAVE2(h0, g1, *o0, *o1);
}

/* block k of what zreorder backward writes from in, which holds dk
   4x4 blocks */
template <class L>
void Fft<L>::zreorder_backward_block(int k, int dk, const Vec* in, Vec* blk)
{
  if constexpr (L::load_by_pairs) {
    /* the streams of blk[0..1], blk[2..3], blk[4..5], blk[6..7]; m scalars each */
    const Scalar *A = (const Scalar*) in, *C = (const Scalar*) (in + 2 * dk);
    const Scalar *B = (const Scalar*) (in + 4 * dk), *D = (const Scalar*) (in + 6 * dk);
    const int     m = 8 * dk;
    const Scalar *c = C + m - 8 * k, *d = D + m - 8 * k;
    UNINTERLEAVE2_FROM(A + 8 * k, blk[0], blk[1]);
    UNINTERLEAVE2_FROM(B + 8 * k, blk[4], blk[5]);
    load_pairs(k ? c : C, c - 2, c - 4, c - 6, &blk[2], &blk[3]);
    load_pairs(k ? d : D, d - 2, d - 4, d - 6, &blk[6], &blk[7]);
  } else {
    UNINTERLEAVE2(in[2 * k], in[2 * k + 1], blk[0], blk[1]);
    UNINTERLEAVE2(in[2 * (2 * dk + k)], in[2 * (2 * dk + k) + 1], blk[4], blk[5]);
    unreversed_pair(dk - 1 - k, dk, in + 2 * dk, &blk[2], &blk[3]);
    unreversed_pair(dk - 1 - k, dk, in + 6 * dk, &blk[6], &blk[7]);
  }
}

/* zreorder backward, then real_preprocess */
template <class L>
void Fft<L>::real_reorder_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
{
  const int dk = Ncvec / lanes; /* number of 4x4 matrix blocks */
  assert(in != out);
  Reg blk[8];
  zreorder_backward_block(0, dk, in, blk);
  Scalar Xr[4], Xi[4];
  real_preprocess_lane0(blk, Xr, Xi);
  real_preprocess_4x4(blk, e, out + 1, true);
  for (int k = 1; k < dk; ++k) {
    zreorder_backward_block(k, dk, in, blk);
    real_preprocess_block(k, blk, e, out);
  }
  real_preprocess_edges(Xr, Xi, Ncvec, out);
}

#undef INTERLEAVE2_TO
#undef UNINTERLEAVE2_FROM
