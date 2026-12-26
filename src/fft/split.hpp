/* Long transforms, which are split into blocks that fit in the cache. Also the calls of
   SplitTop for the first pass of a complex one.

   Contract: The result has the same bits as that of the transform that is not split. Only
   layouts with four lanes split. split_top_fused says whether SplitTop can do the first pass.
   The backward first pass needs a scratch array: split_top_ps gets it from the caller,
   split_top_inplace_ps has it on the stack.

   Needs: Fft, SplitPos (fft.hpp), passes.hpp for the blocks, SplitTop, RealPass<L, 4>
   (radix_real_4.hpp), the flags (pass_policy.hpp), M_SQRT2 and M_SQRT1_2 (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

/*
  Why long transforms are split, and how.

  In a transform that is not split, each pass reads one whole array and writes
  another one. If the two arrays do not fit in the cache, every pass goes
  through memory. An f64 complex transform of 2^20 points then ran at less than
  half of the speed that short ones have in the L1 cache (M2). The split
  transforms go through memory only three or four times. They still access it
  in streams. The four-step algorithm needs strided access, which ran at 13 to
  33 GB/s on an M2. A copy ran at 50 to 87 GB/s.

  The pass with l1 == 1 splits a DFT of length n into p = ifac[2] DFTs of
  length n/p, each on a contiguous block. In a complex transform, and in
  the real backward one, it is the first pass (decimation in frequency):

    block j [i] = w_n^(i*j) sum_a w_p^(a*j) x[i + a*n/p],   DFT(block j)[m] = X[j + p*m]

  so a sweep interleaves the blocks after their DFTs. In the real forward
  transform, it is the last pass (decimation in time). There a sweep comes
  first that deinterleaves: it puts x[j + p*m] into block j.

  The blocks are transformed one after the other, each while it is in the
  cache. A block is split again while it takes more bytes than the split
  threshold of the setup. The DFT of a block has the remaining factors. It uses
  the twiddles of the whole transform, because those of a pass depend only on
  ip*ido. So the result has the same bits as without the split.

  In the complex transforms, two sweeps do two steps at once. split_top_ps does
  the first pass and the step before it, split_cplx_last the interleave and the
  step after it.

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

/* The number of split levels of a DFT with these factors, whose elements have vec_per_elem vectors.
   A block is split while it takes more than split_max bytes and its own blocks have two passes or
   more. One number is enough for all blocks: those of a level have the same length and the same
   factors. */
template <class L>
int Fft<L>::split_levels(const Factors& factors, int vec_per_elem, size_t split_max)
{
  const size_t elem_bytes = vec_per_elem * sizeof(Vec);
  int          n          = factors.length(); /* of a block of the lowest level */
  int          levels     = 0;
  while (factors.count() - levels > 2 && n * elem_bytes > split_max) {
    n /= factors.radix(levels);
    ++levels;
  }
  return levels;
}

/* dst[p*m + j] = block j [m]: p blocks of M elements, each of vec_per_elem vectors (1 or 2) */
template <class L>
template <int vec_per_elem>
void Fft<L>::split_interleave(int p, int M, const Vec* src, Vec* dst)
{
  for (int m = 0; m < M; ++m) {
    for (int j = 0; j < p; ++j) {
      const Vec* element = src + vec_per_elem * ((size_t) j * M + m);
      for (int v = 0; v < vec_per_elem; ++v) dst[v] = element[v];
      dst += vec_per_elem;
    }
  }
}

/* block j [m] = src[p*m + j]: into p blocks of M elements, of one vector each */
template <class L>
void Fft<L>::split_deinterleave(int p, int M, const Vec* src, Vec* dst)
{
  if (sizeof(Vec) >= 16 && M % (int) (64 / sizeof(Vec)) == 0) {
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
      for (int j = 0; j < p; ++j) dst[(size_t) j * M + m] = *src++;
    }
  }
}

/* The transforms of the blocks of a split transform all end in x or all in y. This function returns
   the array that holds res, the result of the last block, which starts at element last. */
template <class L>
typename Fft<L>::Vec* Fft<L>::split_array_of(const Vec* res, size_t last, Vec* x, Vec* y)
{
  return res == x + last ? x : y;
}

/* The arguments of the split transforms below:
     n         the length of the transform, or of the block that the call transforms
     wa, ifac  the twiddles and the factors for this length, as for cfftf1_ps
     levels    the number of split levels that are left, 0 if this block is not split
     thr       the thresholds of the setup, which give the flags of the passes (pf_flags())
     composed  the transform moves its data in one sweep over all levels, not in one per level
   A leaf block is a block that is not split further.

   In a composed complex transform, which has two split levels or more, no level interleaves its
   blocks. This saves a sweep over the array for each level below the top one. The last step of the
   transform, split_cplx_last_composed, reads every element from its leaf block. */

/* The complex DFT of a. Returns the array with the result: a if the DFTs of the leaf blocks have an
   even number of passes, else b. If it is composed and split, it returns what cfft_split_blocks_ps
   returns, the blocks that are not interleaved. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfft_split_ps(int n, Vec* a, Vec* b, const Scalar* wa,
                                            const int* ifac, int isign, int levels, Thresholds thr,
                                            bool composed)
{
  if (!levels)
    return cfftf1_ps(n, a, a, b, wa, ifac, isign, pf_flags(2 * (size_t) n * sizeof(Vec), thr));
  const int p = ifac[2], M = n / p;
  Vec*      res = cfft_split_blocks_ps(n, a, b, wa, ifac, isign, levels, thr, composed);
  if (composed) return res;
  Vec* out = res == a ? b : a;
  split_interleave<2>(p, M, res, out);
  return out;
}

/* The DFTs of the p blocks in b, the output of the first pass. Returns the array with the results,
   a or b, each a block of n/p. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfft_split_sub_ps(int n, Vec* a, Vec* b, const Scalar* wa,
                                                const int* ifac, int isign, int levels,
                                                Thresholds thr, bool composed)
{
  int  p = ifac[2], M = n / p;
  int  sub[IFAC_MAX_SIZE];
  Vec* res = nullptr;
  split_sub_ifac(ifac, sub);
  for (int j = 0; j < p; ++j) {
    res = cfft_split_ps(M, b + 2 * (size_t) j * M, a + 2 * (size_t) j * M, wa + (p - 1) * 2 * M,
                        sub, isign, levels - 1, thr, composed);
  }
  return split_array_of(res, 2 * (size_t) (p - 1) * M, a, b);
}

/* The first pass, from a to b, and the DFTs of the p blocks. levels > 0. Returns the array with the
   results: b if the DFTs of the leaf blocks have an even number of passes, else a. If the transform
   is composed, each level below this one swaps the two, because it does not interleave. */
template <class L>
typename Fft<L>::Vec* Fft<L>::cfft_split_blocks_ps(int n, Vec* a, Vec* b, const Scalar* wa,
                                                   const int* ifac, int isign, int levels,
                                                   Thresholds thr, bool composed)
{
  cfft_pass_ps({wa, ifac[2], 1, n / ifac[2]}, a, b, isign,
               pf_flags(2 * (size_t) n * sizeof(Vec), thr));
  return cfft_split_sub_ps(n, a, b, wa, ifac, isign, levels, thr, composed);
}

/*
  The composed real transforms. The forward transform has one sweep that
  deinterleaves, straight into the leaf blocks, and the backward one has one
  sweep that interleaves them.

  With L split levels there are P = p_1*...*p_L leaf blocks. Leaf block
  J = j_1 + p_1*(j_2 + p_2*(...)) is in block j_l at level l. It gets the
  elements x[J + P*m]. SplitPos gives the position of element J + P*m.

  Each sweep also does the pass of the leaf blocks with ido == 1. That is their
  first forward pass and their last backward one. Its radix must be 8 or 4. If
  it is another one, the transform is not composed (find_route).
*/

/* the radix of the pass that the sweeps of a composed real transform do, 0 if they cannot do it */
[[maybe_unused]] static int split_real_fused(const int* ifac, int levels)
{
  int r = ifac[ifac[1] + 1];
  return levels && (r == 8 || r == 4) ? r : 0;
}

/* The leaf blocks of the n elements of in into dst, through the leaves' first pass, of radix r. A
   row of a leaf block is one butterfly of radix 8 or two of radix 4. */
template <class L>
template <int r>
void Fft<L>::split_real_dein_composed(int n, const int* ifac, int levels, const Vec* RESTRICT in,
                                      Vec* RESTRICT dst)
{
  [[maybe_unused]] static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2;
  LeafGroups                           groups;
  groups.init(n, ifac, levels);
  const int    p1    = ifac[2];
  const size_t M1    = (size_t) (n / p1); /* the distance of the leaf blocks of a group */
  const int    count = groups.count;
  const int    P     = p1 * count; /* the number of leaf blocks */
  const int    l1    = n / P / r;
  const size_t ls    = (size_t) P * l1; /* the distance of the inputs of a butterfly */
  assert(l1 % (8 / r) == 0);
  for (int k = 0; k < l1; k += 8 / r) {
    const Vec* cc = in + (size_t) P * k;
    for (int group = 0; group < count; ++group) {
      /* an offset, not a pointer: after the last block it is beyond the end of the array */
      size_t at = groups.offset();
      for (int j = 0; j < p1; ++j, ++cc, at += M1) {
        Vec* ch = dst + at;
        if constexpr (r == 8) {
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
        } else {
          RealPass<L, 4>::firstf(cc, ls, ch, 1);
          RealPass<L, 4>::firstf(cc + P, ls, ch + 4, 1);
        }
      }
      if (levels > 1) groups.next_group();
    }
    groups.next_row(levels);
  }
}

/* The inverse: the n elements of out from the leaf blocks in src, through the leaves' last pass, of
   radix r */
template <class L>
template <int r>
void Fft<L>::split_real_inter_composed(int n, const int* ifac, int levels, const Vec* RESTRICT src,
                                       Vec* RESTRICT out)
{
  static const Scalar                  two   = 2.f;
  [[maybe_unused]] static const Scalar sqrt2 = (Scalar) M_SQRT2;
  LeafGroups                           groups;
  groups.init(n, ifac, levels);
  const int    p1    = ifac[2];
  const size_t M1    = (size_t) (n / p1); /* the distance of the leaf blocks of a group */
  const int    count = groups.count;
  const int    P     = p1 * count; /* the number of leaf blocks */
  const int    l1    = n / P / r;
  const size_t ls    = (size_t) P * l1; /* the distance of the outputs of a butterfly */
  assert(l1 % (8 / r) == 0);
  for (int k = 0; k < l1; k += 8 / r) {
    Vec* ch = out + (size_t) P * k;
    for (int group = 0; group < count; ++group) {
      size_t at = groups.offset();
      for (int j = 0; j < p1; ++j, ++ch, at += M1) {
        const Vec* cc = src + at;
        if constexpr (r == 8) {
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
        } else {
          RealPass<L, 4>::firstb(cc, 1, ch, ls);
          RealPass<L, 4>::firstb(cc + 4, 1, ch + P, ls);
        }
      }
      if (levels > 1) groups.next_group();
    }
    groups.next_row(levels);
  }
}

/* The composed forward transform after its sweep: the other passes of the leaf blocks, which are in
   x, and then the passes of the levels above. Returns the array with the result, x or y. */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf_split_up_ps(int n, Vec* x, Vec* y, const Scalar* wa,
                                                const int* ifac, int levels, Thresholds thr)
{
  const int pf = pf_flags((size_t) n * sizeof(Vec), thr);
  if (!levels) return rfftf1_ps(n, ifac[1] - 1, x, x, y, wa, ifac, pf);
  const int p = ifac[2], M = n / p;
  int       sub[IFAC_MAX_SIZE];
  split_sub_ifac(ifac, sub);
  Vec* res = nullptr;
  for (int j = 0; j < p; ++j) {
    res = rfftf_split_up_ps(M, x + (size_t) j * M, y + (size_t) j * M, wa + (p - 1) * M, sub,
                            levels - 1, thr);
  }
  const Vec* in  = split_array_of(res, (size_t) (p - 1) * M, x, y);
  Vec*       out = in == x ? y : x;
  rfftf_pass_ps({wa, p, 1, M}, in, out, pf);
  return out;
}

/* The composed backward transform of x before its sweep: the passes of the levels, and then the
   passes of the leaf blocks without the last one. Returns the array with the results, x or y. */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb_split_down_ps(int n, Vec* x, Vec* y, const Scalar* wa,
                                                  const int* ifac, int levels, Thresholds thr)
{
  const int pf = pf_flags((size_t) n * sizeof(Vec), thr);
  if (!levels) return rfftb1_ps(n, ifac[1] - 1, x, x, y, wa, ifac, pf);
  const int p = ifac[2], M = n / p;
  rfftb_pass_ps({wa, p, 1, M}, x, y, pf);
  int sub[IFAC_MAX_SIZE];
  split_sub_ifac(ifac, sub);
  Vec* res = nullptr;
  for (int j = 0; j < p; ++j) {
    res = rfftb_split_down_ps(M, y + (size_t) j * M, x + (size_t) j * M, wa + (p - 1) * M, sub,
                              levels - 1, thr);
  }
  return split_array_of(res, (size_t) (p - 1) * M, x, y);
}

/* Whether the composed backward real transform ends in another array than the one that is not
   composed. The latter also writes the data once per level, to interleave the blocks. The composed
   one interleaves only once, and does a pass of the leaf blocks at the same time. */
[[maybe_unused]] static bool split_real_bwd_flip(bool composed, int levels)
{
  return composed && levels % 2 != 0;
}

/* The real forward FFT of in. Returns the array with the result: a if the FFTs of the leaf blocks
   have an odd number of passes, else b. If the transform is composed, in may be a or b, and then
   the result can be in the other array. If it is not composed, in must not be a. */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftf_split_ps(int n, const Vec* in, Vec* a, Vec* b, const Scalar* wa,
                                             const int* ifac, int levels, Thresholds thr,
                                             bool composed)
{
  const int pf = pf_flags((size_t) n * sizeof(Vec), thr);
  if (!levels) return rfftf1_ps(n, ifac[1], in, a, b, wa, ifac, pf);
  if (composed) {
    /* The transform that is not composed writes a first. It writes the data once more per level
       than this one. So this one starts with b if the number of levels is odd. Then both end in the
       same array. But the sweep must not write over its input. If it would, it writes the other
       array, and the result is in the other array too. */
    Vec* x = levels % 2 != 0 ? b : a;
    if (x == in) x = (x == a ? b : a);
    if (split_real_fused(ifac, levels) == 8) split_real_dein_composed<8>(n, ifac, levels, in, x);
    else split_real_dein_composed<4>(n, ifac, levels, in, x);
    return rfftf_split_up_ps(n, x, x == a ? b : a, wa, ifac, levels, thr);
  }
  assert(in != a);
  const int p = ifac[2], M = n / p;
  int       sub[IFAC_MAX_SIZE];
  split_sub_ifac(ifac, sub);
  split_deinterleave(p, M, in, a);
  const Vec* res = nullptr;
  for (int j = 0; j < p; ++j) {
    res = rfftf_split_ps(M, a + (size_t) j * M, b + (size_t) j * M, a + (size_t) j * M,
                         wa + (p - 1) * M, sub, levels - 1, thr, composed);
  }
  const Vec* blocks = split_array_of(res, (size_t) (p - 1) * M, a, b);
  Vec*       out    = blocks == a ? b : a;
  rfftf_pass_ps({wa, p, 1, M}, blocks, out, pf);
  return out;
}

/* The real backward FFT of a. Returns the array with the result: a if the FFTs of the leaf blocks
   have an even number of passes, else b. If split_real_bwd_flip is true, it is the other one. */
template <class L>
typename Fft<L>::Vec* Fft<L>::rfftb_split_ps(int n, Vec* a, Vec* b, const Scalar* wa,
                                             const int* ifac, int levels, Thresholds thr,
                                             bool composed)
{
  const int pf = pf_flags((size_t) n * sizeof(Vec), thr);
  if (!levels) return rfftb1_ps(n, ifac[1], a, a, b, wa, ifac, pf);
  if (composed) {
    Vec* leaves = rfftb_split_down_ps(n, a, b, wa, ifac, levels, thr);
    Vec* out    = leaves == a ? b : a;
    if (split_real_fused(ifac, levels) == 8)
      split_real_inter_composed<8>(n, ifac, levels, leaves, out);
    else split_real_inter_composed<4>(n, ifac, levels, leaves, out);
    return out;
  }
  const int p = ifac[2], M = n / p;
  rfftb_pass_ps({wa, p, 1, M}, a, b, pf);
  int sub[IFAC_MAX_SIZE];
  split_sub_ifac(ifac, sub);
  Vec* res = nullptr;
  for (int j = 0; j < p; ++j) {
    res = rfftb_split_ps(M, b + (size_t) j * M, a + (size_t) j * M, wa + (p - 1) * M, sub,
                         levels - 1, thr, composed);
  }
  const Vec* blocks = split_array_of(res, (size_t) (p - 1) * M, a, b);
  Vec*       out    = blocks == a ? b : a;
  split_interleave<1>(p, M, blocks, out);
  return out;
}

/* Whether split_top_ps can do the first pass of a complex transform of p*M elements, together with
   the step before it. p is the radix of the pass. */
template <class L>
bool Fft<L>::split_top_fused(int p, int M)
{
  return SplitTop<L>::has_radix(p) && M % 4 == 0;
}

/* The first pass of a complex transform of p*M elements, from in to ch, with the step before it.
   The mode SPLIT_TOP_IL is for the forward transform, which does not use e, tmp and chunk. The
   other modes are for the backward one. They preprocess chunk bytes of each block at a time, into
   tmp. It has room for p*chunk bytes, or for 2*p*M vectors if that is less, and is neither in nor
   ch. */
template <class L>
void Fft<L>::split_top_ps(int p, int mode, int M, const Vec* in, Vec* ch, const Scalar* wa,
                          const Vec* e, Vec* tmp, size_t chunk, int pf)
{
  assert(split_top_fused(p, M) && in != ch);
  SplitTop<L>::call(p, mode, M, in, ch, wa, e, tmp, chunk, pf);
}

/* split_top_ps in place, for the backward transform. There is no third array for the chunks, so
   they are on the stack. The pass reads a copy of x, which this function makes in y, and writes x.
   So the same code runs as out of place. With other code the results could differ in place, because
   a compiler may contract a*b + c into an FMA in one of the two and not in the other.

   The function is out of line. Inline, the array on the stack would be in the frame of every
   transform, and each call would probe the stack. This cost the shortest transforms on x86 up to
   19%. */
template <class L>
void Fft<L>::split_top_inplace_ps(int p, int mode, int M, Vec* x, Vec* y, const Scalar* wa,
                                  const Vec* e, int pf)
{
  alignas(Ops::stack_align) Vec stk[SplitTop<L>::stack_bytes / sizeof(Vec)];
  for (size_t k = 0; k < 2 * (size_t) p * M; ++k) y[k] = x[k];
  split_top_ps(p, mode, M, y, x, wa, e, stk, SplitTop<L>::stack_bytes / SplitTop<L>::max_radix, pf);
}
