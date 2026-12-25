/* Long transforms, which are split into blocks that fit in the cache. Also the calls of
   SplitTop for the first pass of a complex one.

   Contract: The result has the same bits as that of the transform that is not split. Only
   layouts with four lanes split. split_top_fused says whether SplitTop can do the first pass.
   The backward first pass needs a scratch array: split_top_ps gets it from the caller,
   split_top_inplace_ps has it on the stack.

   Needs: Fft, SplitPos (fft.hpp), passes.hpp for the blocks, SplitTop, RADF4_FIRST and
   RADB4_FIRST (radix_real_4.hpp), the flags (pass_policy.hpp), M_SQRT2 and M_SQRT1_2 (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

/*
  Long transforms (issue #130).

  The drivers that do not split run their passes breadth-first: each pass
  sweeps the whole array and ping-pongs between two of them. Once two arrays no
  longer fit in the cache, every pass is a trip through memory, and an f64 complex
  transform of 2^20 points ran at less than half the speed it reached in L1
  on an M2. The split transforms below go through memory three or four times
  instead, and still only in streams: strided access, as the four-step
  algorithm needs, ran at 13-33 GB/s on an M2 against 50-87 for a copy.

  The pass with l1 == 1 splits a DFT of length n into p = ifac[2] DFTs of
  length n/p, each on a contiguous block. In a complex transform, and in
  the real backward one, it is the first pass (decimation in frequency):

    block j [i] = w_n^(i*j) sum_a w_p^(a*j) x[i + a*n/p],   DFT(block j)[m] = X[j + p*m]

  so the blocks' DFTs are followed by a sweep that interleaves them. In the
  real forward transform it is the last pass (decimation in time), and a
  sweep that deinterleaves x[j + p*m] into block j comes first. The blocks
  are transformed one after the other, each while it is in cache, with the
  remaining factors and the twiddles of the full-length plan (those of a
  pass depend only on ip*ido), recursively until a block takes at most
  the setup's split threshold. So the result is bit for bit that of the
  breadth-first drivers. The interleave of the complex transforms is fused
  with the step after it (split_cplx_last), the sweep before the first
  pass with that pass (split_top_ps).

  Arrays of at most split_max_real or split_max_complex bytes
  (pffft_tuning_t) are not split. The best size differs a lot between CPUs,
  and not with their cache sizes alone: about 1 MiB on Intel, 8 MiB on
  Apple and AMD Zen (10 MiB for real transforms on Zen), never (real) or
  8 MiB (complex) on Arm's Neoverse servers, 0.25 MiB on a phone.
  pffft_tuning.h has the values per kind of CPU and the measurements
  behind them.
*/

/* the factors of the DFTs of the blocks: ifac without its first factor */
[[maybe_unused]] static void split_sub_ifac(const int* ifac, int* sub)
{
  const int nf = ifac[1];
  sub[0]       = ifac[0] / ifac[2];
  sub[1]       = nf - 1;
  for (int k = 2; k <= nf; ++k) sub[k] = ifac[k + 1];
}

/* How deep a DFT of these factors, of elements of vec_per_elem vectors, is split:
   into blocks while an array takes more than split_max bytes and the blocks
   have two passes or more. All blocks of a level have the same length and
   factors (split_sub_ifac), so the setup stores the number and the
   transforms count it down (levels). */
template <class L>
int Fft<L>::split_levels(const Factors& factors, int vec_per_elem, size_t split_max)
{
  const size_t elem_bytes = vec_per_elem * sizeof(Vec);
  int          levels     = 0;
  for (int n = factors.length(); factors.count() - levels > 2 && n * elem_bytes > split_max;
       ++levels)
    n /= factors.radix(levels);
  return levels;
}

/* x[p*m + j] = blk_j[m]: p blocks of M elements of e vectors (e = 1 or 2) */
template <class L>
void Fft<L>::split_interleave(int p, int M, int e, const Vec* src, Vec* dst)
{
  if (e == 2) {
    for (int m = 0; m < M; ++m) {
      for (int j = 0; j < p; ++j) {
        dst[0]  = src[2 * ((size_t) j * M + m)];
        dst[1]  = src[2 * ((size_t) j * M + m) + 1];
        dst    += 2;
      }
    }
  } else {
    for (int m = 0; m < M; ++m) {
      for (int j = 0; j < p; ++j) {
        *dst++ = src[(size_t) j * M + m];
      }
    }
  }
}

/* blk_j[m] = x[p*m + j] */
template <class L>
void Fft<L>::split_deinterleave(int p, int M, int e, const Vec* src, Vec* dst)
{
  if (e == 2) {
    for (int m = 0; m < M; ++m) {
      for (int j = 0; j < p; ++j) {
        dst[2 * ((size_t) j * M + m)]      = src[0];
        dst[2 * ((size_t) j * M + m) + 1]  = src[1];
        src                               += 2;
      }
    }
  } else if (sizeof(Vec) >= 16 && M % (int) (64 / sizeof(Vec)) == 0) {
    /* vpl consecutive m of a block at a time: a whole 64-byte line of it,
       which cores that read a line before a partial write of it do not read */
    const int vpl = (int) (64 / sizeof(Vec));
    for (int m = 0; m < M; m += vpl) {
      for (int j = 0; j < p; ++j) {
        for (int k = 0; k < vpl; ++k) dst[(size_t) j * M + m + k] = src[(size_t) k * p + j];
      }
      src += (size_t) vpl * p;
    }
  } else {
    for (int m = 0; m < M; ++m) {
      for (int j = 0; j < p; ++j) {
        dst[(size_t) j * M + m] = *src++;
      }
    }
  }
}

/* The split transforms take levels, the number of split levels left
   (split_levels(); 0: the blocks' DFTs are not split), and thr, the
   setup's thresholds for the flags of the passes (pf_flags()). */

/* Composed interleave (thr.compose): with 2 split levels or more, the levels
   below the top one do not interleave their blocks (a sweep over the array
   each); the last step of the transform (split_cplx_last_composed) reads
   every element from its leaf block instead. */

/* The complex DFT of length n of a, into a or b (the returned one): a if the
   blocks' DFTs have an even number of passes, as cfftf1_ps(n, a, a, b, ...)
   would. ifac and wa as for cfftf1_ps. With thr.compose and levels > 0 it
   does not interleave: it returns the blocks where cfft_split_blocks_ps
   left them. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfft_split_ps(int n, Vec* a, Vec* b, const Scalar* wa,
                                            const int* ifac, int isign, int levels, Thresholds thr)
{
  if (!levels)
    return cfftf1_ps(n, a, a, b, wa, ifac, isign, pf_flags(2 * (size_t) n * sizeof(Vec), thr));
  const int p = ifac[2], M = n / p;
  Vec*      res = cfft_split_blocks_ps(n, a, b, wa, ifac, isign, levels, thr);
  /* composed: the last step of the whole transform reads the blocks where
     they are (split_cplx_last_composed) */
  if (thr.compose) return res;
  if (res == b) {
    split_interleave(p, M, 2, b, a);
    return a;
  }
  split_interleave(p, M, 2, a, b);
  return b;
}

/* the DFTs of the p blocks of b, the output of the first pass of
   cfft_split_blocks_ps: returns a or b, as that */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfft_split_sub_ps(int n, Vec* a, Vec* b, const Scalar* wa,
                                                const int* ifac, int isign, int levels,
                                                Thresholds thr)
{
  int  p = ifac[2], M = n / p;
  int  sub[IFAC_MAX_SIZE];
  Vec* res = nullptr;
  split_sub_ifac(ifac, sub);
  for (int j = 0; j < p; ++j) {
    res = cfft_split_ps(M, b + 2 * (size_t) j * M, a + 2 * (size_t) j * M, wa + (p - 1) * 2 * M,
                        sub, isign, levels - 1, thr);
  }
  /* every block ends in the same array: res is block p-1 of a or b */
  return (res == b + 2 * (size_t) (p - 1) * M) ? b : a;
}

/* The first pass and the DFTs of the blocks of cfft_split_ps: returns a or b,
   the array that holds the p results, each a block of n/p; b if the blocks'
   DFTs, cfftf1_ps calls, have an even number of passes. levels > 0. With
   thr.compose the levels below do not interleave, and each of them flips
   that array. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfft_split_blocks_ps(int n, Vec* a, Vec* b, const Scalar* wa,
                                                   const int* ifac, int isign, int levels,
                                                   Thresholds thr)
{
  cfft_pass_ps(ifac[2], n / ifac[2], 1, a, b, wa, isign,
               pf_flags(2 * (size_t) n * sizeof(Vec), thr) & pass_flags);
  return cfft_split_sub_ps(n, a, b, wa, ifac, isign, levels, thr);
}

/*
  The composed real split (thr.compose). With L split levels the
  forward transform deinterleaves once, straight into the leaf blocks (the
  blocks that are not split further): leaf block
  J = j_1 + p_1*(j_2 + p_2*(...)) (j_l its block at level l; P = p_1*...*p_L
  leaf blocks) gets the elements x[J + P*m] at SplitPos's offset of
  J + P*m. The backward transform interleaves once, from them. The sweeps
  also do the leaves' first forward pass (their last backward one, ido ==
  1), of radix 8 or 4; where it has another radix the split is not
  composed (find_route).
*/

/* the radix of the leaves' pass the sweeps do, 0 for none */
[[maybe_unused]] static int split_real_fused(const int* ifac, int levels)
{
  int r = ifac[ifac[1] + 1];
  return levels && (r == 8 || r == 4) ? r : 0;
}

/* The leaf blocks of the composed sweeps, J = j_1 + p_1*J' in the order of
   the elements: the inner loop takes j_1 (p_1 blocks M_1 apart), the walker
   hi the J' of the levels below (SplitPos of the blocks of the top level;
   none with one level). hi.off is the offset of J' plus the element in the
   block (m) that the walker advances by one per row of J'. P gets the number
   of leaf blocks. Both results are reference parameters: if the function
   returns one of them, GCC makes longer loops on PowerPC. */
[[maybe_unused]] static void split_real_hi_init(SplitPos& hi, int& P, int n, const int* ifac,
                                                int levels)
{
  int sub[IFAC_MAX_SIZE];
  P = ifac[2];
  split_sub_ifac(ifac, sub);
  hi.init(n / ifac[2], sub, levels - 1);
  for (int l = 0; l < levels - 1; ++l) P *= hi.p[l];
}

/* The walk of split_real_dein_composed and split_real_inter_composed, in
   their variables: rows k of the l1 rows of every leaf block, ROWS at a
   time (hi.off is 8*k at row k); per row, the leaf blocks in the order of
   their elements x[J + P*m], P/p1 groups (hi: the levels below the top) of
   p1 blocks M1 apart. LIN, declared by LIN_DECL at a row, steps through the
   linear array, one vector per block; LEAF, declared by LEAF_DECL at a
   group, through the leaf blocks, M1 per block. The last argument is the
   body, a block. */
#define SPLIT_REAL_WALK(ROWS, LIN_DECL, LIN, LEAF_DECL, LEAF, ...) \
  for (k = 0; k < l1; k += ROWS) {                                 \
    LIN_DECL;                                                      \
    for (Jh = 0; Jh < P / p1; ++Jh) {                              \
      LEAF_DECL;                                                   \
      for (j = 0; j < p1; ++j, ++LIN, LEAF += M1) __VA_ARGS__      \
      if (levels > 1) hi.next();                                   \
    }                                                              \
    hi.off += levels > 1 ? 7 : 8;                                  \
  }

/* forward: the leaf blocks of the n elements of in into dst, through the
   leaves' first pass, of radix r (8 or 4: Real8::radf8, Real4::radf4 of ido == 1) */
template <class L>
void Fft<L>::split_real_dein_composed(int n, const int* ifac, int levels, int r,
                                      const Vec* RESTRICT in, Vec* RESTRICT dst)
{
  static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2;
  const int           p1          = ifac[2];
  const size_t        M1          = (size_t) (n / p1);
  SplitPos            hi;
  int                 P, k, Jh, j;
  split_real_hi_init(hi, P, n, ifac, levels);
  if (r == 8) {
    const int    l1 = n / P / 8;
    const size_t ls = (size_t) P * l1; /* the legs' stride */
    SPLIT_REAL_WALK(1, const Vec* cc = in + (size_t) P * k, cc, Vec* ch = dst + hi.off, ch, {
      Reg x0 = cc[0], x1 = cc[1 * ls], x2 = cc[2 * ls], x3 = cc[3 * ls];
      Reg x4 = cc[4 * ls], x5 = cc[5 * ls], x6 = cc[6 * ls], x7 = cc[7 * ls];
      Reg a0 = VADD(x0, x4), a1 = VADD(x1, x5), a2 = VADD(x2, x6), a3 = VADD(x3, x7);
      Reg b0 = VSUB(x0, x4), b1 = VSUB(x1, x5), b2 = VSUB(x2, x6), b3 = VSUB(x3, x7);
      Reg s02 = VADD(a0, a2), s13 = VADD(a1, a3);
      Reg t1 = SVMUL(minus_hsqt2, VSUB(b3, b1));
      Reg t2 = SVMUL(minus_hsqt2, VADD(b1, b3));
      ch[0]  = VADD(s02, s13);
      ch[1]  = VADD(b0, t1);
      ch[2]  = VSUB(t2, b2);
      ch[3]  = VSUB(a0, a2);
      ch[4]  = VSUB(a3, a1);
      ch[5]  = VSUB(b0, t1);
      ch[6]  = VADD(b2, t2);
      ch[7]  = VSUB(s02, s13);
    })
  } else {
    /* two rows per block at a time: 8 consecutive vectors per block, as
       radix 8 writes */
    const int    l1 = n / P / 4;
    const size_t ls = (size_t) P * l1;
    assert(r == 4 && l1 % 2 == 0);
    /* laid out by hand: clang-format takes the braces of the body for those of
       the function */
    /* clang-format off */
    SPLIT_REAL_WALK(2, const Vec* cc = in + (size_t) P * k, cc, Vec* ch = dst + hi.off, ch, {
      { RADF4_FIRST(cc[0], cc[ls], cc[2 * ls], cc[3 * ls], ch[0], ch[1], ch[2], ch[3]); }
      { RADF4_FIRST(cc[P], cc[P + ls], cc[P + 2 * ls], cc[P + 3 * ls], ch[4], ch[5], ch[6], ch[7]); }
    })
  }
}
/* clang-format on */

/* backward: the n elements of out from the leaf blocks in src, through the
   leaves' last pass, of radix r (8 or 4: Real8::radb8, Real4::radb4 of ido == 1) */
template <class L>
void Fft<L>::split_real_inter_composed(int n, const int* ifac, int levels, int r,
                                       const Vec* RESTRICT src, Vec* RESTRICT out)
{
  static const Scalar two   = 2.f;
  static const Scalar sqrt2 = (Scalar) M_SQRT2;
  const int           p1    = ifac[2];
  const size_t        M1    = (size_t) (n / p1);
  SplitPos            hi;
  int                 P, k, Jh, j;
  split_real_hi_init(hi, P, n, ifac, levels);
  if (r == 8) {
    const int    l1 = n / P / 8;
    const size_t ls = (size_t) P * l1;
    SPLIT_REAL_WALK(1, Vec* ch = out + (size_t) P * k, ch, const Vec* cc = src + hi.off, cc, {
      Reg x0 = cc[0], r1 = cc[1], i1 = cc[2], r2 = cc[3];
      Reg i2 = cc[4], r3 = cc[5], i3 = cc[6], x4 = cc[7];
      Reg s = VADD(x0, x4), d = VSUB(x0, x4);
      Reg r2x2 = SVMUL(two, r2), i2x2 = SVMUL(two, i2);
      Reg e0 = VADD(s, r2x2), e2 = VSUB(s, r2x2);
      Reg e1 = VSUB(d, i2x2), e3 = VADD(d, i2x2);
      Reg pp = VSUB(r1, r3), qq = VADD(i1, i3);
      Reg o0     = SVMUL(two, VADD(r1, r3));
      Reg o2     = SVMUL(two, VSUB(i3, i1));
      Reg o1     = SVMUL(sqrt2, VSUB(pp, qq));
      Reg o3     = SVMUL(sqrt2, VADD(pp, qq));
      ch[0 * ls] = VADD(e0, o0);
      ch[4 * ls] = VSUB(e0, o0);
      ch[1 * ls] = VADD(e1, o1);
      ch[5 * ls] = VSUB(e1, o1);
      ch[2 * ls] = VADD(e2, o2);
      ch[6 * ls] = VSUB(e2, o2);
      ch[3 * ls] = VSUB(e3, o3);
      ch[7 * ls] = VADD(e3, o3);
    })
  } else {
    const int    l1 = n / P / 4;
    const size_t ls = (size_t) P * l1;
    Reg          tr1, tr2, tr3, tr4;
    assert(r == 4 && l1 % 2 == 0);
    /* clang-format off */
    SPLIT_REAL_WALK(2, Vec* ch = out + (size_t) P * k, ch, const Vec* cc = src + hi.off, cc, {
      { RADB4_FIRST(cc[0], cc[3], cc[2], cc[1], ch[0], ch[ls], ch[2 * ls], ch[3 * ls]); }
      { RADB4_FIRST(cc[4], cc[7], cc[6], cc[5], ch[P], ch[P + ls], ch[P + 2 * ls], ch[P + 3 * ls]); }
    })
  }
}
/* clang-format on */
#undef SPLIT_REAL_WALK

/* rfftf1_ps from its second pass on, the first one (radix ifac[nf+1],
   ido == 1) done: in holds its output */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf1_from2_ps(int n, Vec* in, Vec* work1, Vec* work2,
                                              const Scalar* wa, const int* ifac, int pf_mask)
{
  Vec*                       out = work2;
  int                        nf  = ifac[1];
  int                        l2  = n / ifac[nf + 1];
  int                        iw  = n - 1 - (ifac[nf + 1] - 1);
  [[maybe_unused]] const int pf  = pf_mask & pass_flags;
  assert(in == work1 && nf >= 2); /* a split's leaves have 2 passes or more */
  for (int k1 = 2; k1 <= nf; ++k1) {
    int kh   = nf - k1;
    int ip   = ifac[kh + 2];
    int l1   = l2 / ip;
    int ido  = n / l2;
    iw      -= (ip - 1) * ido;
    rfftf_pass_ps(ip, ido, l1, in, out, &wa[iw], pf);
    l2 = l1;
    if (out == work2) {
      out = work1;
      in  = work2;
    } else {
      out = work2;
      in  = work1;
    }
  }
  return in;
}

/* rfftb1_ps without its last pass (radix ifac[nf+1], ido == 1) */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb1_but_last_ps(int n, const Vec* input_readonly, Vec* work1,
                                                 Vec* work2, const Scalar* wa, const int* ifac,
                                                 int pf_mask)
{
  Vec*                       in       = (Vec*) input_readonly;
  Vec*                       out      = work2;
  int                        last     = ifac[1] - 1;
  int                        l1       = 1;
  int                        iw       = 0;
  [[maybe_unused]] const int pf       = pf_mask & pass_flags;
  [[maybe_unused]] const int pf_first = (pf_mask & PF_FIRST ? PF_ALL : 0) | (pf_mask & PF_LINES);
  assert(in == work1 && last >= 1); /* a split's leaves have 2 passes or more */
  if constexpr (L::prefetch) {
    rfftb1_passes(1, 1, n, wa, ifac, pf_first, l1, iw, in, out, work1, work2);
    rfftb1_passes(2, last, n, wa, ifac, pf, l1, iw, in, out, work1, work2);
  } else {
    rfftb1_passes(1, last, n, wa, ifac, pf, l1, iw, in, out, work1, work2);
  }
  return in;
}

/* the composed forward after the sweep: the FFTs of the leaf blocks in x
   (their first pass done) and the passes of the levels above; returns
   x or y, the one with the result */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf_split_up_ps(int n, Vec* x, Vec* y, const Scalar* wa,
                                                const int* ifac, int levels, Thresholds thr)
{
  [[maybe_unused]] const int pf = pf_flags((size_t) n * sizeof(Vec), thr);
  if (!levels) return rfftf1_from2_ps(n, x, x, y, wa, ifac, pf);
  const int p = ifac[2], M = n / p;
  int       sub[IFAC_MAX_SIZE];
  split_sub_ifac(ifac, sub);
  Vec* res = nullptr;
  for (int j = 0; j < p; ++j) {
    res = rfftf_split_up_ps(M, x + (size_t) j * M, y + (size_t) j * M, wa + (p - 1) * M, sub,
                            levels - 1, thr);
  }
  if (res == y + (size_t) (p - 1) * M) {
    rfftf_pass_ps(p, M, 1, y, x, wa, pf & pass_flags);
    return x;
  }
  rfftf_pass_ps(p, M, 1, x, y, wa, pf & pass_flags);
  return y;
}

/* the composed backward before the sweep: the passes of the levels and the
   FFTs of the leaf blocks (without their last pass) of x; returns x or
   y, the one with the leaf blocks */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb_split_down_ps(int n, Vec* x, Vec* y, const Scalar* wa,
                                                  const int* ifac, int levels, Thresholds thr)
{
  [[maybe_unused]] const int pf = pf_flags((size_t) n * sizeof(Vec), thr);
  if (!levels) return rfftb1_but_last_ps(n, x, x, y, wa, ifac, pf);
  const int p = ifac[2], M = n / p;
  rfftb_pass_ps(p, M, 1, x, y, wa, pf & pass_flags);
  int sub[IFAC_MAX_SIZE];
  split_sub_ifac(ifac, sub);
  Vec* res = nullptr;
  for (int j = 0; j < p; ++j) {
    res = rfftb_split_down_ps(M, y + (size_t) j * M, x + (size_t) j * M, wa + (p - 1) * M, sub,
                              levels - 1, thr);
  }
  return res == y + (size_t) (p - 1) * M ? y : x;
}

/* whether the composed backward real transform ends in the other array than
   the uncomposed one: it moves the data levels + 1 + (the leaves' passes,
   one fewer) times, that one 2*levels + (the leaves' passes) */
[[maybe_unused]] static bool split_real_bwd_flip(bool composed, int levels)
{
  return composed && levels % 2 != 0;
}

/* The real forward FFT of length n of in, into a or b (the returned one): a if
   the blocks' FFTs have an odd number of passes; composed (thr.compose), the
   other one where the sweep would otherwise write over in (in place). in is
   not written unless it is a or b. Uncomposed, in is not a. */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf_split_ps(int n, const Vec* in, Vec* a, Vec* b, const Scalar* wa,
                                             const int* ifac, int levels, Thresholds thr)
{
  [[maybe_unused]] const int pf = pf_flags((size_t) n * sizeof(Vec), thr);
  if (!levels) return rfftf1_ps(n, in, a, b, wa, ifac, pf);
  if (thr.compose) {
    /* the sweep, the leaves' passes (one fewer) and one per level
       move the data: the sweep writes x so that the result ends where the
       uncomposed transform has it, but not over in */
    int  r = split_real_fused(ifac, levels), nfl = ifac[1] - levels;
    Vec* want = (nfl & 1) ? a : b;
    Vec* x    = ((nfl + levels) & 1) ? want : (want == a ? b : a);
    if (x == in) x = (x == a ? b : a); /* in place: the result ends in the other one */
    split_real_dein_composed(n, ifac, levels, r, in, x);
    return rfftf_split_up_ps(n, x, x == a ? b : a, wa, ifac, levels, thr);
  }
  assert(in != a);
  const int p = ifac[2], M = n / p;
  int       sub[IFAC_MAX_SIZE];
  split_sub_ifac(ifac, sub);
  split_deinterleave(p, M, 1, in, a);
  const Vec* res = nullptr;
  for (int j = 0; j < p; ++j) {
    res = rfftf_split_ps(M, a + (size_t) j * M, b + (size_t) j * M, a + (size_t) j * M,
                         wa + (p - 1) * M, sub, levels - 1, thr);
  }
  if (res == b + (size_t) (p - 1) * M) {
    rfftf_pass_ps(p, M, 1, b, a, wa, pf & pass_flags);
    return a;
  }
  rfftf_pass_ps(p, M, 1, a, b, wa, pf & pass_flags);
  return b;
}

/* The real backward FFT of length n of a, into a or b (the returned one): a if
   the blocks' FFTs have an even number of passes, uncomposed; composed, the
   other one where split_real_bwd_flip. */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb_split_ps(int n, Vec* a, Vec* b, const Scalar* wa,
                                             const int* ifac, int levels, Thresholds thr)
{
  [[maybe_unused]] const int pf = pf_flags((size_t) n * sizeof(Vec), thr);
  if (!levels) return rfftb1_ps(n, a, a, b, wa, ifac, pf);
  if (thr.compose) {
    const int r      = split_real_fused(ifac, levels);
    Vec*      leaves = rfftb_split_down_ps(n, a, b, wa, ifac, levels, thr);
    Vec*      out    = leaves == a ? b : a;
    split_real_inter_composed(n, ifac, levels, r, leaves, out);
    return out;
  }
  const int p = ifac[2], M = n / p;
  rfftb_pass_ps(p, M, 1, a, b, wa, pf & pass_flags);
  int sub[IFAC_MAX_SIZE];
  split_sub_ifac(ifac, sub);
  Vec* res = nullptr;
  for (int j = 0; j < p; ++j) {
    res = rfftb_split_ps(M, b + (size_t) j * M, a + (size_t) j * M, wa + (p - 1) * M, sub,
                         levels - 1, thr);
  }
  if (res == b + (size_t) (p - 1) * M) {
    split_interleave(p, M, 1, b, a);
    return a;
  }
  split_interleave(p, M, 1, a, b);
  return b;
}

/* whether split_top_ps does the first pass of a split complex transform with
   p = ifac[2] of n = p*M (else the sweep and cfft_pass_ps do) */
template <class L>
bool Fft<L>::split_top_fused(int p, int M)
{
  return SplitTop<L>::has_radix(p) && M % 4 == 0;
}

/* mode SPLIT_TOP_IL is the forward transform (tmp unused), the others are
   backward: they preprocess chunk bytes of each block at a time into tmp
   (p*chunk bytes, or 2*p*M vectors), which is neither in nor ch */
template <class L>
void Fft<L>::split_top_ps(int p, int mode, int M, const Vec* in, Vec* ch, const Scalar* wa,
                          const Vec* e, Vec* tmp, size_t chunk, int pf)
{
  assert(split_top_fused(p, M) && in != ch);
  SplitTop<L>::call(p, mode, M, in, ch, wa, e, tmp, chunk, pf);
}

/* split_top_ps in place, for the backward transform: there is no third array
   for the chunks, so the pass reads a copy of x, made in y, with the chunks on
   the stack, and writes x. It so computes as out of place (a compiler may
   contract a*b + c into an FMA in one code path and not in another, and then
   the results would differ in place). Out of line, so that the stack array is
   not in the frame of every transform (a probe per call, which cost the
   shortest transforms on x86 up to 19%). */
template <class L>
void Fft<L>::split_top_inplace_ps(int p, int mode, int M, Vec* x, Vec* y, const Scalar* wa,
                                  const Vec* e, int pf)
{
  alignas(Ops::stack_align) Vec stk[SplitTop<L>::stack_bytes / sizeof(Vec)];
  for (size_t k = 0; k < 2 * (size_t) p * M; ++k) y[k] = x[k];
  split_top_ps(p, mode, M, y, x, wa, e, stk, SplitTop<L>::stack_bytes / SplitTop<L>::max_radix, pf);
}

#undef RADF4_FIRST
#undef RADB4_FIRST
