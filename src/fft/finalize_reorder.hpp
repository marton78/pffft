/* The step of finalize.hpp fused with zreorder, for the ordered output. Also the last step of
   the split complex transforms (split_cplx_last...).

   Contract: A function computes what the two steps compute one after the other. The input and
   the output are different arrays.

   Needs: Fft, finalize_blocks.hpp, the macros of finalize.hpp, SplitPos (fft.hpp), M_SQRT2 and
   M_SQRT1_2 (sizes.hpp).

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

/* INTERLEAVE2(a, b, p[0], p[1]) and UNINTERLEAVE2(p[0], p[1], a, b) */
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

/* the 4x4 block k of cplx_finalize_reorder, with the same arithmetic: element
   4k+q in x[2q], x[2q+1] */
template <class L>
void Fft<L>::cplx_finalize_block(const Vec* in, const Vec* e, int k, Vec* x)
{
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
  CPLX_FINALIZE_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e, k, x[0], x[1], x[2], x[3], x[4], x[5], x[6],
                    x[7]);
}

/* the loop of cplx_finalize_reorder, nb blocks per step (a constant) */
template <class L>
void Fft<L>::cplx_finalize_reorder_loop(int dk, const Vec* in, Vec* out, const Vec* e, const int nb)
{
  int k, s;
  Reg x[2][8];
  /* element 4k+q goes to k + q*dk; one pointer per q, which gcc stores
     through in pairs (with out + 2*(q*dk + k) it doesn't) */
  Vec *out0 = out, *out1 = out + 2 * dk, *out2 = out + 4 * dk, *out3 = out + 6 * dk;
  for (k = 0; k < dk; k += nb) {
    for (s = 0; s < nb; ++s) cplx_finalize_block(in, e, k + s, x[s]);
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][0], x[s][1], out0 + 2 * (k + s));
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][2], x[s][3], out1 + 2 * (k + s));
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][4], x[s][5], out2 + 2 * (k + s));
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][6], x[s][7], out3 + 2 * (k + s));
  }
}

/* cplx_finalize, then zreorder forward: element lanes*k+q + s*Ncvec to pair
   k + s*dk (stream s). lines (PF_LINES): with 16-byte vectors, two blocks per
   step, so that each of the 4 streams gets a whole 64-byte line (4 vectors) at
   a time rather than half of one. With eight lanes each stream gets a pair of
   32- or 64-byte vectors per block. */
#define INTERLEAVE8_(s)   INTERLEAVE2(r##s, i##s, out[2 * (k + s * dk)], out[2 * (k + s * dk) + 1]);
#define UNINTERLEAVE8_(s) UNINTERLEAVE2(in[2 * (k + s * dk)], in[2 * (k + s * dk) + 1], r##s, i##s);
template <class L>
void Fft<L>::cplx_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                   [[maybe_unused]] int lines)
{
  int dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  if constexpr (lanes == 4) {
    if (lines && sizeof(Vec) == 16 && dk % 2 == 0) cplx_finalize_reorder_loop(dk, in, out, e, 2);
    else cplx_finalize_reorder_loop(dk, in, out, e, 1);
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
  int k, dk = Ncvec / lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  if constexpr (lanes == 4) {
    Reg        r0, i0, r1, i1, r2, i2, r3, i3;
    Reg        sr0, dr0, sr1, dr1, si0, di0, si1, di1;
    const Vec *in0 = in, *in1 = in + 2 * dk, *in2 = in + 4 * dk, *in3 = in + 6 * dk;
    for (k = 0; k < dk; ++k) {
      UNINTERLEAVE2_FROM(in0 + 2 * k, r0, i0);
      UNINTERLEAVE2_FROM(in1 + 2 * k, r1, i1);
      UNINTERLEAVE2_FROM(in2 + 2 * k, r2, i2);
      UNINTERLEAVE2_FROM(in3 + 2 * k, r3, i3);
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
    }
  } else { /* eight lanes */
    for (k = 0; k < dk; ++k) {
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

/* the loop of real_finalize_reorder without L::store_by_pairs, nb blocks per
   step (a constant); o:
   block 0, which the caller has computed. Each stream gets its vectors in
   ascending order, 2*nb at a time: with nb = 2 (PF_LINES, 16-byte vectors,
   dk even) or 32-byte vectors a whole 64-byte line. The backward streams lie
   a vector off the lines (block 0 writes one vector), so each step writes
   the vector of the block before (carried in ca, cb), its own and the first
   of the next block, or that of the last vector, which comes from block 0
   (fa0, fb0). */
template <class L>
void Fft<L>::real_finalize_reorder_loop(int dk, const Vec* in, Vec* out, const Vec* e, Vec* o,
                                        const int nb)
{
  Vec *fa = out, *fb = out + 4 * dk;          /* forward streams */
  Vec *ra = out + 4 * dk, *rb = out + 8 * dk; /* backward streams, filled from the end */
  Reg  q[8], ga0, ga1, gb0, gb1, ca, cb, ha, hb, fa0, fb0, a0, a1, b0, b1;
  Reg  x0, x1, y0, y1, h0, h1, n0, n1, j0, j1, m0, m1;
  int  k;
  INTERLEAVE2(o[2], o[3], ga0, ga1);
  ca  = VSWAPHL(ga0, ga1);
  ha  = ga1;
  fa0 = ga0;
  INTERLEAVE2(o[6], o[7], gb0, gb1);
  cb  = VSWAPHL(gb0, gb1);
  hb  = gb1;
  fb0 = gb0;
  INTERLEAVE2(o[0], o[1], a0, a1);
  INTERLEAVE2(o[4], o[5], b0, b1);
  if (nb == 1) {
    fa[0]  = a0;
    fa[1]  = a1;
    fa    += 2;
    fb[0]  = b0;
    fb[1]  = b1;
    fb    += 2;
    for (k = 1; k < dk; ++k) {
      real_finalize_4x4(&in[8 * k - 1], &in[8 * k + 0], in + 8 * k + 1, e + k * 6, o);
      INTERLEAVE2(o[0], o[1], x0, x1);
      INTERLEAVE2(o[4], o[5], y0, y1);
      INTERLEAVE2(o[2], o[3], h0, h1);
      INTERLEAVE2(o[6], o[7], n0, n1);
      fa[0]  = x0;
      fa[1]  = x1;
      fa    += 2;
      fb[0]  = y0;
      fb[1]  = y1;
      fb    += 2;
      ra    -= 2;
      ra[0]  = VSWAPHL(ha, h0);
      ra[1]  = ca;
      rb    -= 2;
      rb[0]  = VSWAPHL(hb, n0);
      rb[1]  = cb;
      ca     = VSWAPHL(h0, h1);
      ha     = h1;
      cb     = VSWAPHL(n0, n1);
      hb     = n1;
    }
    ra    -= 2;
    ra[0]  = VSWAPHL(ha, fa0);
    ra[1]  = ca;
    rb    -= 2;
    rb[0]  = VSWAPHL(hb, fb0);
    rb[1]  = cb;
    return;
  }
  /* the steps take blocks k and k+1 (k odd), the last one block dk-1 */
  for (k = 1; k < dk; k += 2) {
    real_finalize_4x4(&in[8 * k - 1], &in[8 * k + 0], in + 8 * k + 1, e + k * 6, o);
    INTERLEAVE2(o[0], o[1], x0, x1);
    INTERLEAVE2(o[4], o[5], y0, y1);
    INTERLEAVE2(o[2], o[3], h0, h1);
    INTERLEAVE2(o[6], o[7], n0, n1);
    if (k + 1 < dk) {
      real_finalize_4x4(&in[8 * k + 7], &in[8 * k + 8], in + 8 * k + 9, e + k * 6 + 6, q);
      INTERLEAVE2(q[2], q[3], j0, j1);
      INTERLEAVE2(q[6], q[7], m0, m1);
    } else {
      j0 = fa0;
      m0 = fb0;
      j1 = m1 = VZERO(); /* j1, m1 unused */
    }
    fa[0]  = a0;
    fa[1]  = a1;
    fa[2]  = x0;
    fa[3]  = x1;
    fa    += 4;
    fb[0]  = b0;
    fb[1]  = b1;
    fb[2]  = y0;
    fb[3]  = y1;
    fb    += 4;
    ra    -= 4;
    ra[0]  = VSWAPHL(h1, j0);
    ra[1]  = VSWAPHL(h0, h1);
    ra[2]  = VSWAPHL(ha, h0);
    ra[3]  = ca;
    rb    -= 4;
    rb[0]  = VSWAPHL(n1, m0);
    rb[1]  = VSWAPHL(n0, n1);
    rb[2]  = VSWAPHL(hb, n0);
    rb[3]  = cb;
    if (k + 1 < dk) {
      INTERLEAVE2(q[0], q[1], a0, a1);
      INTERLEAVE2(q[4], q[5], b0, b1);
      ca = VSWAPHL(j0, j1);
      ha = j1;
      cb = VSWAPHL(m0, m1);
      hb = m1;
    }
  }
}

/* real_finalize, then zreorder forward. The finalize writes a
   block of 8 vectors o[0..7] per k; the reorder sends o[0..1] and o[4..5]
   forward from out and out + N/2, o[2..3] and o[6..7] backward from out + N/2
   and out + N, as reversed_copy does (real_finalize_reorder_loop). lines
   (PF_LINES): each stream a whole 64-byte line at a time. */
template <class L>
void Fft<L>::real_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e, int lines)
{
  int                 dk = Ncvec / lanes; /* number of 4x4 matrix blocks */
  Reg                 o[8];
  Reg                 cr_v = in[0], ci_v = in[Ncvec * 2 - 1], zero = VZERO();
  Scalar              xr0, xi0, xr1, xi1, xr2, xi2, xr3, xi3;
  Union               cr, ci;
  static const Scalar s = (Scalar) (M_SQRT1_2);
  assert(in != out);
  cr.v = cr_v;
  ci.v = ci_v;

  /* block 0, as real_finalize, with its lanes 0 set in registers
     (VSET_LANE0): set through memory, GCC and MSVC kept o[] there and loaded
     each vector right after the store of its lane, which store forwarding
     cannot serve, a stall of 10 to 15 cycles per vector */
  real_finalize_4x4(&zero, &zero, in + 1, e, o);
  REAL_FINALIZE_EDGE(REAL_FINALIZE_SET_REG);

  if constexpr (L::store_by_pairs) {
    (void) lines; /* each stream gets a whole line per block */
    /* the streams of o[0..1], o[2..3], o[4..5], o[6..7]; m scalars each */
    Scalar *A = (Scalar*) out, *C = (Scalar*) (out + 2 * dk), *B = (Scalar*) (out + 4 * dk),
           *D   = (Scalar*) (out + 6 * dk);
    const int m = 8 * dk;
    int       k;
    INTERLEAVE2_TO(o[0], o[1], A);
    INTERLEAVE2_TO(o[4], o[5], B);
    store_pairs(o[2], o[3], C, C + m - 2, C + m - 4, C + m - 6);
    store_pairs(o[6], o[7], D, D + m - 2, D + m - 4, D + m - 6);
    for (k = 1; k < dk; ++k) {
      Scalar *c = C + m - 8 * k, *d = D + m - 8 * k;
      real_finalize_4x4(&in[8 * k - 1], &in[8 * k + 0], in + 8 * k + 1, e + k * 6, o);
      INTERLEAVE2_TO(o[0], o[1], A + 8 * k);
      INTERLEAVE2_TO(o[4], o[5], B + 8 * k);
      store_pairs(o[2], o[3], c, c - 2, c - 4, c - 6);
      store_pairs(o[6], o[7], d, d - 2, d - 4, d - 6);
    }
  } else {
    if (lines && sizeof(Vec) == 16 && dk % 2 == 0) real_finalize_reorder_loop(dk, in, out, e, o, 2);
    else real_finalize_reorder_loop(dk, in, out, e, o, 1);
  }
}

/* block k of the forward split_cplx_last, with the same arithmetic, from
   the elements at block j, index m on (which it advances): element 4k+q in
   x[2q], x[2q+1] */
template <class L>
void Fft<L>::split_cplx_last_block(int p, int M, const Vec* src, const Vec* e, int k, int& j,
                                   int& m, Vec* x)
{
  Reg r[4], i[4];
  Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  for (int q = 0; q < 4; ++q) {
    const Vec* s = src + 2 * ((size_t) j * M + m);
    r[q]         = s[0];
    i[q]         = s[1];
    if (++j == p) {
      j = 0;
      ++m;
    }
  }
  CPLX_FINALIZE_4X4(r[0], i[0], r[1], i[1], r[2], i[2], r[3], i[3], e, k, x[0], x[1], x[2], x[3],
                    x[4], x[5], x[6], x[7]);
}

/* The last step of a split complex transform (cfft_split_blocks_ps): the
   interleave of its p blocks of M, fused with cplx_finalize (forward,
   reorder == 0), with that and zreorder (forward, reorder == 1), or with
   the INTERLEAVE2 that ends a backward transform (backward == 1). Element K of
   the DFT is element K / p of block K % p. */
/* the forward loop of split_cplx_last, nb blocks per step (a constant) */
template <class L>
void Fft<L>::split_cplx_last_loop(int p, int M, const Vec* src, Vec* out, const Vec* e, int reorder,
                                  const int nb)
{
  const int dk = p * M / lanes;
  int       j = 0, m = 0; /* block and index of element 4k + q */
  Reg       x[2][8];
  /* one pointer per q, as in cplx_finalize_reorder_loop */
  Vec *out0 = out, *out1 = out + 2 * dk, *out2 = out + 4 * dk, *out3 = out + 6 * dk;
  for (int k = 0; k < dk; k += nb) {
    for (int s = 0; s < nb; ++s) split_cplx_last_block(p, M, src, e, k + s, j, m, x[s]);
    if (reorder) {
      for (int s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][0], x[s][1], out0 + 2 * (k + s));
      for (int s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][2], x[s][3], out1 + 2 * (k + s));
      for (int s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][4], x[s][5], out2 + 2 * (k + s));
      for (int s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][6], x[s][7], out3 + 2 * (k + s));
    } else {
      for (int q = 0; q < 4; ++q) {
        out[8 * k + 2 * q]     = x[0][2 * q];
        out[8 * k + 2 * q + 1] = x[0][2 * q + 1];
      }
    }
  }
}

template <class L>
void Fft<L>::split_cplx_last(int p, int M, const Vec* src, Vec* out, const Vec* e, int backward,
                             int reorder, int lines)
{
  const int Ncvec = p * M, dk = Ncvec / lanes;
  int       j = 0, m = 0; /* block and index of element k */
  assert(src != out);
  if (backward) {
    for (int k = 0; k < Ncvec; ++k) {
      const Vec* y = src + 2 * ((size_t) j * M + m);
      INTERLEAVE2(y[0], y[1], out[2 * k], out[2 * k + 1]);
      if (++j == p) {
        j = 0;
        ++m;
      }
    }
    return;
  }
  /* with the reorder, PF_LINES and 16-byte vectors two blocks per step, so
     that each of the 4 streams gets a whole 64-byte line at a time */
  if (reorder && lines && sizeof(Vec) == 16 && dk % 2 == 0)
    split_cplx_last_loop(p, M, src, out, e, 1, 2);
  else split_cplx_last_loop(p, M, src, out, e, reorder, 1);
}

/* block k of the forward split_cplx_last_composed, as split_cplx_last_block */
template <class L>
void Fft<L>::split_cplx_last_cblock(const Vec* src, const Vec* e, int k, SplitPos& pos, Vec* x)
{
  Reg r[4], i[4];
  Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  for (int q = 0; q < 4; ++q) {
    const Vec* s = src + 2 * pos.off;
    r[q]         = s[0];
    i[q]         = s[1];
    pos.next();
  }
  CPLX_FINALIZE_4X4(r[0], i[0], r[1], i[1], r[2], i[2], r[3], i[3], e, k, x[0], x[1], x[2], x[3],
                    x[4], x[5], x[6], x[7]);
}

template <class L>
void Fft<L>::split_cplx_last_cloop(int Ncvec, const Vec* src, Vec* out, const Vec* e, SplitPos& pos,
                                   int reorder, const int nb)
{
  const int dk = Ncvec / lanes;
  Reg       x[2][8];
  Vec *     out0 = out, *out1 = out + 2 * dk, *out2 = out + 4 * dk, *out3 = out + 6 * dk;
  for (int k = 0; k < dk; k += nb) {
    for (int s = 0; s < nb; ++s) split_cplx_last_cblock(src, e, k + s, pos, x[s]);
    if (reorder) {
      for (int s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][0], x[s][1], out0 + 2 * (k + s));
      for (int s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][2], x[s][3], out1 + 2 * (k + s));
      for (int s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][4], x[s][5], out2 + 2 * (k + s));
      for (int s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][6], x[s][7], out3 + 2 * (k + s));
    } else {
      for (int q = 0; q < 4; ++q) {
        out[8 * k + 2 * q]     = x[0][2 * q];
        out[8 * k + 2 * q + 1] = x[0][2 * q + 1];
      }
    }
  }
}

/* split_cplx_last for a transform of levels >= 2 split levels composed
   (thr.compose): Ncvec elements, ifac as in the setup */
template <class L>
void Fft<L>::split_cplx_last_composed(int Ncvec, const int* ifac, int levels, const Vec* src,
                                      Vec* out, const Vec* e, int backward, int reorder, int lines)
{
  assert(src != out);
  const int dk = Ncvec / lanes;
  SplitPos  pos;
  pos.init(Ncvec, ifac, levels);
  if (backward) {
    for (int k = 0; k < Ncvec; ++k) {
      const Vec* y = src + 2 * pos.off;
      INTERLEAVE2(y[0], y[1], out[2 * k], out[2 * k + 1]);
      pos.next();
    }
    return;
  }
  if (reorder && lines && sizeof(Vec) == 16 && dk % 2 == 0)
    split_cplx_last_cloop(Ncvec, src, out, e, pos, 1, 2);
  else split_cplx_last_cloop(Ncvec, src, out, e, pos, reorder, 1);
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

/* zreorder backward, then real_preprocess. Block 0, which also
   gives the scalars of the edges, comes before the loop, which then holds
   nothing but the other blocks. */
template <class L>
void Fft<L>::real_reorder_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e)
{
  int                 k, q, dk      = Ncvec / lanes; /* number of 4x4 matrix blocks */
  Union               Xr, Xi, *uout = (Union*) out;
  Reg                 blk[8];
  Scalar              cr0, ci0, cr1, ci1, cr2, ci2, cr3, ci3;
  static const Scalar s = (Scalar) M_SQRT2;
  assert(in != out);
  zreorder_backward_block(0, dk, in, blk);
  for (q = 0; q < 4; ++q) {
    REAL_PREPROCESS_GATHER(blk, q);
  }
  real_preprocess_4x4(blk, e, out + 1, true); /* will write only 6 values */
  for (k = 1; k < dk; ++k) {
    zreorder_backward_block(k, dk, in, blk);
    real_preprocess_4x4(blk, e + k * 6, out - 1 + k * 8, false);
  }
  REAL_PREPROCESS_EDGE(uout, Ncvec);
}

#undef CPLX_FINALIZE_4X4
#undef CPLX_PREPROCESS_4X4
#undef REAL_FINALIZE_EDGE
#undef REAL_FINALIZE_SET_REG
#undef REAL_PREPROCESS_GATHER
#undef REAL_PREPROCESS_EDGE
