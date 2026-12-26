/* Long transforms, which are split into blocks that fit in the cache: the drivers and the sweeps
   (Split), and the calls of SplitTop for the first pass of a complex one. Also the position in a
   composed transform (SplitPos, LeafGroups).

   Contract: The result has the same bits as that of the transform that is not split. Only
   layouts with four lanes split. SplitTop::fused says whether SplitTop can do the first pass.
   The backward first pass needs a scratch array: split_top_ps gets it from the caller,
   split_top_inplace_ps has it on the stack.

   Needs: the layout (pffft_layout.hpp), Plan and Passes (passes.hpp), Factors (factors.hpp),
   SplitTop, RealPass<L, 4> (radix_real_4.hpp), RadixList (radix.hpp), M_SQRT2 and M_SQRT1_2
   (sizes.hpp).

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

  The pass with l1 == 1, of radix p, splits a DFT of length n into p DFTs of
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

namespace {

/* The position of element K in the leaf blocks of a composed split transform with L levels. The
   index is K = j_1 + p_1*(j_2 + p_2*(... + p_L*m)): the element is in block j_l at level l, and it
   is element m of its leaf block. The position `off` is j_1*M_1 + ... + j_L*M_L + m, where M_l is
   the length of the blocks of level l. It counts elements: 2 vectors in a complex transform, 1 in a
   real one. next() steps from K to K + 1. */
struct SplitPos
{
  /* p and M are the radix and the ido of the pass of the level. They are copies: with a pointer to
     the plan, Clang reloads the pointer from the stack several times per block on x86. They stand
     next to j: with an array for each of the three, GCC vectorizes the short loop of init(). */
  struct Level
  {
    int    p, j;
    size_t M;
  };
  Level  level[Factors::max_count];
  int    levels;
  size_t off;

  /* goes to element 0; passes: one per level */
  void init(const Pass* passes, int count)
  {
    levels = count;
    off    = 0;
    for (int l = 0; l < levels; ++l) level[l] = {passes[l].ip, 0, (size_t) passes[l].ido};
  }

  ALWAYS_INLINE(void) next()
  {
    int l  = 0;
    off   += level[0].M;
    while (++level[l].j == level[l].p) {
      level[l].j  = 0;
      off        -= level[l].p * level[l].M;
      if (++l == levels) {
        off += 1;
        return;
      }
      off += level[l].M;
    }
  }
};

/* The position of the composed real sweeps in the leaf blocks of a split transform. A sweep handles
   eight consecutive vectors of a leaf block at a time (a row) and goes through all leaf blocks
   before it takes the next row. The leaf blocks come in the order of their elements,
   J = j_1 + p_1*J'. A group is the p_1 blocks with the same J'. They are M_1 vectors apart, so a
   plain loop walks over them. `lower` gives the start of each group: it is the position in the
   levels below the top one. With a single level there is only one group. */
struct LeafGroups
{
  int      count; /* the number of groups */
  SplitPos lower;

  /* goes to the first row of the first group; passes: one per level, as for SplitPos */
  void init(const Pass* passes, int levels)
  {
    lower.init(passes + 1, levels - 1);
    count = 1;
    for (int l = 1; l < levels; ++l) count *= passes[l].ip;
  }
  /* the first vector of the row in the first block of the group */
  ALWAYS_INLINE(size_t) offset() const { return lower.off; }
  /* only for a transform with several levels */
  ALWAYS_INLINE(void) next_group() { lower.next(); }
  /* To be called after the last group. With several levels, next_group() has then gone on to the
     next vector of the first group, one of the eight. */
  ALWAYS_INLINE(void) next_row(int levels) { lower.off += levels > 1 ? 7 : 8; }
};

/* The drivers of the split transforms, and their sweeps.

   Each recursion has a function that is out of line. Without it, GCC would inline several levels of
   the recursion: that made transform_long several times as long. */
template <class L> struct Split
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;

  /* The number of split levels of a DFT with these factors, whose elements have vec_per_elem
     vectors. A block is split while it takes more than split_max bytes and its own blocks have two
     passes or more. One number is enough for all blocks: those of a level have the same length and
     the same factors. */
  static int split_levels(const Factors& factors, int vec_per_elem, size_t split_max)
  {
    const size_t elem_bytes = vec_per_elem * sizeof(Vec);
    int          n          = factors.length; /* of a block of the lowest level */
    int          levels     = 0;
    while (factors.count - levels > 2 && n * elem_bytes > split_max) {
      n /= factors.radix[levels];
      ++levels;
    }
    return levels;
  }

  /* dst[p*m + j] = block j [m]: p blocks of M elements, each of vec_per_elem vectors (1 or 2) */
  template <int vec_per_elem>
  static NEVER_INLINE(void) split_interleave(int p, int M, const Vec* src, Vec* dst)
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
  static NEVER_INLINE(void) split_deinterleave(int p, int M, const Vec* src, Vec* dst)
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

  /* The transforms of the blocks of a split transform all end in x or all in y. This function
     returns the array that holds res, the result of the last block, which starts at element
     last. */
  static Vec* split_array_of(const Vec* res, size_t last, Vec* x, Vec* y)
  {
    return res == x + last ? x : y;
  }

  /* The arguments of the split transforms below:
       plan      the plan of the whole transform
       first     The first pass of the block that the call transforms. Each pass before plan.leaf()
                 belongs to one level: it splits a block into as many blocks as its radix, whose
                 first pass is the next one of the plan. A block that starts with plan.leaf() is a
                 leaf block. It is not split further, and has all passes from there to the end of
                 the plan.
       composed  the transform moves its data in one sweep over all levels, not in one per level

     In a composed complex transform, which has two split levels or more, no level interleaves its
     blocks. This saves a sweep over the array for each level below the top one. The last step of
     the transform, split_cplx_last_composed, reads every element from its leaf block. */

  /* The complex DFT of a. Returns the array with the result: a if the DFTs of the leaf blocks have
     an even number of passes, else b. If it is composed and split, it returns what
     cfft_split_blocks_ps returns, the blocks that are not interleaved. */
  static NEVER_INLINE(Vec*) cfft_split_ps(const Plan& plan, const Pass* first, Vec* a, Vec* b,
                                          int isign, bool composed)
  {
    if (first == plan.leaf()) return Passes<L>::cfftf1_ps(first, plan.end(), a, a, b, isign);
    Vec* res = cfft_split_blocks_ps(plan, first, a, b, isign, composed);
    if (composed) return res;
    Vec* out = res == a ? b : a;
    split_interleave<2>(first->ip, first->ido, res, out);
    return out;
  }

  /* The DFTs of the blocks in b, the output of the first pass. Returns the array with the results,
     a or b. */
  static Vec* cfft_split_sub_ps(const Plan& plan, const Pass* first, Vec* a, Vec* b, int isign,
                                bool composed)
  {
    const size_t size = 2 * (size_t) first->ido; /* the vectors of a block */
    Vec*         res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      res = cfft_split_ps(plan, first + 1, b + j * size, a + j * size, isign, composed);
    }
    return split_array_of(res, (first->ip - 1) * size, a, b);
  }

  /* The first pass, from a to b, and the DFTs of its blocks. Returns the array with the results: b
     if the DFTs of the leaf blocks have an even number of passes, else a. If the transform is
     composed, each level below this one swaps the two, because it does not interleave. */
  static NEVER_INLINE(Vec*) cfft_split_blocks_ps(const Plan& plan, const Pass* first, Vec* a,
                                                 Vec* b, int isign, bool composed)
  {
    Passes<L>::cfft_pass_ps(*first, a, b, isign);
    return cfft_split_sub_ps(plan, first, a, b, isign, composed);
  }

  /*
    The composed real transforms. The forward transform has one sweep that
    deinterleaves, straight into the leaf blocks, and the backward one has one
    sweep that interleaves them.

    With L split levels there are P = p_1*...*p_L leaf blocks. Leaf block
    J = j_1 + p_1*(j_2 + p_2*(...)) is in block j_l at level l. It gets the
    elements x[J + P*m]. SplitPos gives the position of element J + P*m.

    Each sweep also does the pass of the leaf blocks with ido == 1, the last one
    of the plan. That is their first forward pass and their last backward one. If
    the sweeps cannot do its radix, the transform is not composed (find_route).
  */
  using SplitSweepRadices = RadixList<8, 4>;

  /* The leaf blocks of the elements of in into dst, through the leaves' first pass, of radix r. A
     row of a leaf block is one butterfly of radix 8 or two of radix 4. */
  template <int r>
  static NEVER_INLINE(void) split_real_dein_composed(const Plan& plan, const Vec* RESTRICT in,
                                                     Vec* RESTRICT dst)
  {
    [[maybe_unused]] static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2;
    LeafGroups                           groups;
    groups.init(plan.first(), plan.levels);
    const int    p1 = plan.first()->ip;
    const size_t M1 = (size_t) plan.first()->ido; /* the distance of the leaf blocks of a group */
    const int    count = groups.count;
    const int    P     = p1 * count; /* the number of leaf blocks */
    const int    l1    = plan.last()->l1;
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
        if (plan.levels > 1) groups.next_group();
      }
      groups.next_row(plan.levels);
    }
  }

  /* The inverse: the elements of out from the leaf blocks in src, through the leaves' last pass, of
     radix r */
  template <int r>
  static NEVER_INLINE(void) split_real_inter_composed(const Plan& plan, const Vec* RESTRICT src,
                                                      Vec* RESTRICT out)
  {
    static const Scalar                  two   = 2.f;
    [[maybe_unused]] static const Scalar sqrt2 = (Scalar) M_SQRT2;
    LeafGroups                           groups;
    groups.init(plan.first(), plan.levels);
    const int    p1 = plan.first()->ip;
    const size_t M1 = (size_t) plan.first()->ido; /* the distance of the leaf blocks of a group */
    const int    count = groups.count;
    const int    P     = p1 * count; /* the number of leaf blocks */
    const int    l1    = plan.last()->l1;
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
        if (plan.levels > 1) groups.next_group();
      }
      groups.next_row(plan.levels);
    }
  }

  /* The composed forward transform after its sweep: the other passes of the leaf blocks, which are
     in x, and then the passes of the levels above. Returns the array with the result, x or y. */
  static NEVER_INLINE(Vec*) rfftf_split_up_ps(const Plan& plan, const Pass* first, Vec* x, Vec* y)
  {
    if (first == plan.leaf()) return Passes<L>::rfftf1_ps(first, plan.end() - 1, x, x, y);
    const size_t size = first->ido;
    Vec*         res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      res = rfftf_split_up_ps(plan, first + 1, x + j * size, y + j * size);
    }
    const Vec* in  = split_array_of(res, (first->ip - 1) * size, x, y);
    Vec*       out = in == x ? y : x;
    Passes<L>::rfftf_pass_ps(*first, in, out);
    return out;
  }

  /* The composed backward transform of x before its sweep: the passes of the levels, and then the
     passes of the leaf blocks without the last one. Returns the array with the results, x or y. */
  static NEVER_INLINE(Vec*) rfftb_split_down_ps(const Plan& plan, const Pass* first, Vec* x, Vec* y)
  {
    if (first == plan.leaf()) return Passes<L>::rfftb1_ps(first, plan.end() - 1, x, x, y);
    Passes<L>::rfftb_pass_ps(*first, x, y, first->pf);
    const size_t size = first->ido;
    Vec*         res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      res = rfftb_split_down_ps(plan, first + 1, y + j * size, x + j * size);
    }
    return split_array_of(res, (first->ip - 1) * size, x, y);
  }

  /* Whether the composed backward real transform ends in another array than the one that is not
     composed. The latter also writes the data once per level, to interleave the blocks. The
     composed one interleaves only once, and does a pass of the leaf blocks at the same time. */
  static bool split_real_bwd_flip(bool composed, int levels) { return composed && levels % 2 != 0; }

  /* The real forward FFT of in. Returns the array with the result: a if the FFTs of the leaf blocks
     have an odd number of passes, else b. If the transform is composed, in may be a or b, and then
     the result can be in the other array. If it is not composed, in must not be a. */
  static NEVER_INLINE(Vec*) rfftf_split_ps(const Plan& plan, const Pass* first, const Vec* in,
                                           Vec* a, Vec* b, bool composed)
  {
    if (first == plan.leaf()) return Passes<L>::rfftf1_ps(first, plan.end(), in, a, b);
    if (composed) {
      /* The transform that is not composed writes a first. It writes the data once more per level
         than this one. So this one starts with b if the number of levels is odd. Then both end in
         the same array. But the sweep must not write over its input. If it would, it writes the
         other array, and the result is in the other array too. */
      Vec* x = plan.levels % 2 != 0 ? b : a;
      if (x == in) x = (x == a ? b : a);
      SplitSweepRadices::dispatch(plan.last()->ip, [&](auto R) ALWAYS_INLINE_LAMBDA {
        split_real_dein_composed<R>(plan, in, x);
      });
      return rfftf_split_up_ps(plan, first, x, x == a ? b : a);
    }
    assert(in != a);
    split_deinterleave(first->ip, first->ido, in, a);
    const size_t size = first->ido;
    const Vec*   res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      res = rfftf_split_ps(plan, first + 1, a + j * size, b + j * size, a + j * size, composed);
    }
    const Vec* blocks = split_array_of(res, (first->ip - 1) * size, a, b);
    Vec*       out    = blocks == a ? b : a;
    Passes<L>::rfftf_pass_ps(*first, blocks, out);
    return out;
  }

  /* The real backward FFT of a. Returns the array with the result: a if the FFTs of the leaf blocks
     have an even number of passes, else b. If split_real_bwd_flip is true, it is the other one. */
  static NEVER_INLINE(Vec*) rfftb_split_ps(const Plan& plan, const Pass* first, Vec* a, Vec* b,
                                           bool composed)
  {
    if (first == plan.leaf()) return Passes<L>::rfftb1_ps(first, plan.end(), a, a, b);
    if (composed) {
      Vec* leaves = rfftb_split_down_ps(plan, first, a, b);
      Vec* out    = leaves == a ? b : a;
      SplitSweepRadices::dispatch(plan.last()->ip, [&](auto R) ALWAYS_INLINE_LAMBDA {
        split_real_inter_composed<R>(plan, leaves, out);
      });
      return out;
    }
    Passes<L>::rfftb_pass_ps(*first, a, b, first->pf);
    const size_t size = first->ido;
    Vec*         res  = nullptr;
    for (int j = 0; j < first->ip; ++j) {
      res = rfftb_split_ps(plan, first + 1, b + j * size, a + j * size, composed);
    }
    const Vec* blocks = split_array_of(res, (first->ip - 1) * size, a, b);
    Vec*       out    = blocks == a ? b : a;
    split_interleave<1>(first->ip, first->ido, blocks, out);
    return out;
  }

  /* The first pass of a complex transform of p*M elements, from in to ch, with the step before it.
     The mode SPLIT_TOP_IL is for the forward transform, which does not use e, tmp and chunk. The
     other modes are for the backward one. They preprocess chunk bytes of each block at a time, into
     tmp. It has room for p*chunk bytes, or for 2*p*M vectors if that is less, and is neither in nor
     ch. */
  static NEVER_INLINE(void) split_top_ps(const Pass& pass, int mode, const Vec* in, Vec* ch,
                                         const Vec* e, Vec* tmp, size_t chunk)
  {
    assert(SplitTop<L>::fused(pass.ip, pass.ido) && in != ch);
    SplitTop<L>::call(pass.ip, mode, pass.ido, in, ch, pass.wa, e, tmp, chunk, pass.pf);
  }

  /* split_top_ps in place, for the backward transform. There is no third array for the chunks, so
     they are on the stack. The pass reads a copy of x, which this function makes in y, and writes
     x. So the same code runs as out of place. With other code the results could differ in place,
     because a compiler may contract a*b + c into an FMA in one of the two and not in the other.

     The function is out of line. Inline, the array on the stack would be in the frame of every
     transform, and each call would probe the stack. This cost the shortest transforms on x86 up to
     19%. */
  static NEVER_INLINE(void) split_top_inplace_ps(const Pass& pass, int mode, Vec* x, Vec* y,
                                                 const Vec* e)
  {
    alignas(Ops::stack_align) Vec stk[SplitTop<L>::stack_bytes / sizeof(Vec)];
    for (size_t k = 0; k < 2 * (size_t) pass.ip * pass.ido; ++k) y[k] = x[k];
    split_top_ps(pass, mode, y, x, e, stk, SplitTop<L>::stack_bytes / SplitTop<L>::max_radix);
  }
};

} /* namespace */
