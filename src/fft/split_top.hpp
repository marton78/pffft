/* The first pass of a complex transform, fused with the sweep over the array before it:
   SplitTop.

   Contract: The result has the same bits as that of the sweep and the pass one after the
   other.

   Needs: the layout (pffft_layout.hpp), the flags and PF_PREFETCH (pass_policy.hpp), the
   butterflies of radix 3 and 5 (butterflies.hpp) and 4 (Cplx4), CPLX_PREPROCESS_4X4
   (finalize_blocks.hpp). instances_split_eight.hpp instantiates its kernels.

   License: see pffft_priv_impl.hpp. */

/*
  The first pass of a split complex transform (cfft_split_blocks_ps) fused
  with the sweep before it: the UNINTERLEAVE2 of the forward transform
  (SPLIT_TOP_IL), or the cplx_preprocess (SPLIT_TOP_PRE) or
  cplx_reorder_preprocess (SPLIT_TOP_RPRE) of the backward one. That saves
  a sweep over the array, which out of cache made 4 to 7% of a transform.
  The butterflies are those of Cplx3, Cplx4 and Cplx5 with l1 == 1, for
  the same results bit for bit (PASSF3_BFLY, Cplx4::bfly, PASSF5_BFLY),
  in a loop of their own rather than a load option of those loops: that
  cost double-precision complex transforms in cache up to 3.4% on an M2.

  The p inputs of element m of the pass are elements m + j*M (block j) of
  what the sweep writes. The preprocess makes 4 elements, 4G to 4G+3, from
  the 8 vectors of its group G, so the backward pass needs M % 4 == 0
  (split_top_fused). It preprocesses chunk_bytes of each block
  into tmp, the scratch array of the blocks' DFTs, then runs the pass over
  them. Read group by group, the 4p streams of the reorder (4 per block)
  made the ordered backward transform up to 12% slower than the two sweeps
  on an M2, and chunks of 2 KiB were still slower. Chunks of 64 to 512 KiB
  were about equally fast on the M2, of 16 to 256 KiB on a MediaTek MT6878.

  A template of the layout L, as Cplx3: body is the loop for a radix p and
  a mode; split_top<P, Mode>, out of line, is the kernel for one radix and
  mode, and inlines body once for each set of flags that the radix has;
  call() and call_il() pick the kernel for p. The forward mode is built for
  four and for eight lanes (cfftf_il_ps uses it), the backward ones, those of
  the split transforms, for four only. A further radix goes into has_radix()
  (and max_radix), its butterfly into bfly(), and its kernels into call(),
  call_il() and the list of instances (in instances_split_eight.hpp).
*/
namespace {
constexpr int SPLIT_TOP_IL   = 0;
constexpr int SPLIT_TOP_PRE  = 1;
constexpr int SPLIT_TOP_RPRE = 2;

template <class L> struct SplitTop
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the type of the kernels split_top<P, Mode> */
  using Kernel = void(int M, const Vec* in, Vec* ch, const Scalar* wa, const Vec* e, Vec* tmp,
                      size_t chunk, int pf);

  /* the radices that have kernels */
  static constexpr bool has_radix(int p) { return p == 3 || p == 4 || p == 5; }
  /* the largest of them: x in body() and the chunks that
     split_top_inplace_ps() has on the stack are made for it */
  static constexpr int max_radix = 5;
  /* the backward modes preprocess this many bytes of each block at a time */
  static constexpr size_t chunk_bytes = 131072;
  /* in place they have an array of this size on the stack, for the chunks of
     all blocks together */
  static constexpr size_t stack_bytes = 16384;
  /* whether the layout has the backward modes */
  static constexpr bool backward = L::lanes == 4;

  /* x[0..7]: elements 4G to 4G+3 (real and imaginary vectors) of the output of
     cplx_preprocess (mode SPLIT_TOP_PRE) or of cplx_reorder_preprocess
     (SPLIT_TOP_RPRE) of in; dk = Ncvec/4 */
  static ALWAYS_INLINE(void) pre_group(int mode, const Vec* in, size_t G, size_t dk, const Vec* e,
                                       Vec* x)
  {
    Reg r0, i0, r1, i1, r2, i2, r3, i3;
    Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
    if (mode == SPLIT_TOP_PRE) {
      const Vec* g = in + 8 * G;
      r0           = g[0];
      i0           = g[1];
      r1           = g[2];
      i1           = g[3];
      r2           = g[4];
      i2           = g[5];
      r3           = g[6];
      i3           = g[7];
    } else {
      const Vec* g = in + 2 * G;
      UNINTERLEAVE2(g[0], g[1], r0, i0);
      UNINTERLEAVE2(g[2 * dk], g[2 * dk + 1], r1, i1);
      UNINTERLEAVE2(g[4 * dk], g[4 * dk + 1], r2, i2);
      UNINTERLEAVE2(g[6 * dk], g[6 * dk + 1], r3, i3);
    }
    e += 6 * G;
    CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e[0], e[1], e[2], e[3], e[4], e[5]);
    x[0] = r0;
    x[1] = i0;
    x[2] = r1;
    x[3] = i1;
    x[4] = r2;
    x[5] = i2;
    x[6] = r3;
    x[7] = i3;
  }

  /* the butterflies of Cplx3::body, Cplx4::body and Cplx5::body for
     element i/2: input j is x[2j], x[2j+1], output j goes to ch[i + j*ido] */
  static ALWAYS_INLINE(void) bfly3(const Vec* x, Vec* ch, int i, int ido, const Scalar* wa1,
                                   const Scalar* wa2, const Scalar fsign, const int pf)
  {
    static const Scalar taur = (Scalar) -0.5;
    Scalar              taui = (Scalar) 0.86602540378443864676 * fsign;
    Reg                 tr2, ti2, cr2, ci2, cr3, ci3, dr2, di2, dr3, di3;
    Scalar              wr1, wi1, wr2, wi2;
    PF_PREFETCH(pf, ch + i, 1);
    PF_PREFETCH(pf, ch + i + ido, 1);
    PF_PREFETCH(pf, ch + i + 2 * ido, 1);
    PASSF3_BFLY(x[0], x[1], x[2], x[3], x[4], x[5], wa1, wa2, i, ch[i], ch[i + 1], ch[i + ido],
                ch[i + ido + 1], ch[i + 2 * ido], ch[i + 2 * ido + 1]);
  }

  /* the radix-4 butterflies for e elements (x[8s..8s+7]: element s) at i:
     Cplx4::bfly; with e = 2 each output stream gets its two elements, a
     whole 64-byte line with 16-byte vectors, at a time */
  static ALWAYS_INLINE(void) bfly4(const Vec* x, Vec* ch, int i, int ido, const Scalar* wa,
                                   const Scalar fsign, const int pf, const int e)
  {
    Reg o[8], q[8];
    PF_PREFETCH(pf, ch + i, 1);
    PF_PREFETCH(pf, ch + i + 1 * ido, 1);
    PF_PREFETCH(pf, ch + i + 2 * ido, 1);
    PF_PREFETCH(pf, ch + i + 3 * ido, 1);
    if (e == 1) {
      Cplx4<L>::bfly(x, 2, wa + i, wa + ido + i, wa + 2 * ido + i, fsign, ch + i, ido);
      return;
    }
    Cplx4<L>::bfly(x, 2, wa + i, wa + ido + i, wa + 2 * ido + i, fsign, o, 2);
    Cplx4<L>::bfly(x + 8, 2, wa + i + 2, wa + ido + i + 2, wa + 2 * ido + i + 2, fsign, q, 2);
    for (int j = 0; j < 4; ++j) {
      ch[i + j * ido]     = o[2 * j];
      ch[i + j * ido + 1] = o[2 * j + 1];
      ch[i + j * ido + 2] = q[2 * j];
      ch[i + j * ido + 3] = q[2 * j + 1];
    }
  }

  static ALWAYS_INLINE(void) bfly5(const Vec* x, Vec* ch, int i, int ido, const Scalar* wa1,
                                   const Scalar* wa2, const Scalar* wa3, const Scalar* wa4,
                                   const Scalar fsign)
  {
    static const Scalar tr11 = (Scalar) 0.30901699437494742410;
    const Scalar        ti11 = (Scalar) 0.95105651629515357212 * fsign;
    static const Scalar tr12 = (Scalar) -0.80901699437494742410;
    const Scalar        ti12 = (Scalar) 0.58778525229247312917 * fsign;
    Reg ci2, ci3, ci4, ci5, di3, di4, di5, di2, cr2, cr3, cr5, cr4, ti2, ti3, ti4, ti5, dr3, dr4,
        dr5, dr2, tr2, tr3, tr4, tr5;
    Scalar wr1, wi1, wr2, wi2, wr3, wi3, wr4, wi4;
    /* Cplx5::body's cc_ref(i-1, j) and cc_ref(i, j) */
#define xr(j) x[2 * ((j) - 1)]
#define xi(j) x[2 * ((j) - 1) + 1]
    PASSF5_BFLY(xr(1), xi(1), xr(2), xi(2), xr(3), xi(3), xr(4), xi(4), xr(5), xi(5), wa1, wa2, wa3,
                wa4, i, ch[i], ch[i + 1], ch[i + ido], ch[i + ido + 1], ch[i + 2 * ido],
                ch[i + 2 * ido + 1], ch[i + 3 * ido], ch[i + 3 * ido + 1], ch[i + 4 * ido],
                ch[i + 4 * ido + 1]);
#undef xr
#undef xi
  }

  /* e elements at i (x[2p*s..]: element s); e > 1 only with p == 4 */
  static ALWAYS_INLINE(void) bfly(const int p, const Vec* x, Vec* ch, int i, int ido,
                                  const Scalar* wa, const Scalar fsign, const int pf, const int e)
  {
    if (p == 3) bfly3(x, ch, i, ido, wa, wa + ido, fsign, pf);
    else if (p == 4) bfly4(x, ch, i, ido, wa, fsign, pf, e);
    else bfly5(x, ch, i, ido, wa, wa + ido, wa + 2 * ido, wa + 3 * ido, fsign);
  }

  /* the radix-p pass with l1 == 1 over the p blocks of M elements of what the
     sweep of mode would write from in, into ch; wa, fsign as for the kernels
     of Cplx3, Cplx4 and Cplx5 */
  static ALWAYS_INLINE(void) body(const int p, const int mode, int M, const Vec* in, Vec* ch,
                                  const Scalar* wa, [[maybe_unused]] const Vec* e,
                                  [[maybe_unused]] Vec* tmp, [[maybe_unused]] size_t chunk,
                                  const Scalar fsign, const int pf)
  {
    const int ido = 2 * M;
    /* elements per step: 2 with PF_LINES, p == 4 and 16-byte vectors, so that
       each output stream gets a whole 64-byte line at a time (ido = 2M, a
       multiple of 8: split_top_fused) */
    const int ne = (pf & PF_LINES) && p == 4 && sizeof(Vec) == 16 ? 2 : 1;
    Reg       x[2 * max_radix * 2];
    if (mode == SPLIT_TOP_IL) {
      for (int i = 0; i < ido; i += 2 * ne) {
        for (int s = 0; s < ne; ++s) {
          for (int j = 0; j < p; ++j) {
            UNINTERLEAVE2(in[i + 2 * s + j * ido], in[i + 2 * s + j * ido + 1],
                          x[2 * p * s + 2 * j], x[2 * p * s + 2 * j + 1]);
          }
        }
        bfly(p, x, ch, i, ido, wa, fsign, pf, ne);
      }
    } else if constexpr (backward) {
      /* the preprocess of chunk bytes of each block into tmp, then
         the pass over them: reading the 4p streams of the reorder group by
         group, or in chunks of 2 KiB, took more time than the sweep it saves */
      size_t dk = (size_t) p * M / 4, Mg = M / 4, gn;
      size_t C = chunk / (8 * sizeof(Vec)); /* groups; tmp holds p*8*C vectors */
      if (C > Mg) C = Mg;
      if (C < 1) C = 1;
      for (size_t g0 = 0; g0 < Mg; g0 += gn) {
        gn = Mg - g0 < C ? Mg - g0 : C;
        for (int j = 0; j < p; ++j) {
          for (size_t g = 0; g < gn; ++g) {
            pre_group(mode, in, j * Mg + g0 + g, dk, e, tmp + 8 * (j * C + g));
          }
        }
        for (int i = 0; i < (int) (8 * gn); i += 2 * ne) {
          for (int s = 0; s < ne; ++s) {
            for (int j = 0; j < p; ++j) {
              x[2 * p * s + 2 * j]     = tmp[8 * j * C + i + 2 * s];
              x[2 * p * s + 2 * j + 1] = tmp[8 * j * C + i + 2 * s + 1];
            }
          }
          bfly(p, x, ch, (int) (8 * g0) + i, ido, wa, fsign, pf, ne);
        }
      }
    }
  }

  /* the pass for radix P and mode Mode with the flags pf: only P == 4 has a
     PF_LINES version. One function per radix and mode: with all of them in
     one, MSVC's x64 code generator took 388 s on it with SSE2's two-vector
     f64 type, and hours once radix 4 had its PF_LINES versions */
  template <int P, int Mode>
  static NEVER_INLINE(void) split_top(int M, const Vec* in, Vec* ch, const Scalar* wa, const Vec* e,
                                      Vec* tmp, size_t chunk, [[maybe_unused]] int pf)
  {
    static_assert(has_radix(P) && (Mode == SPLIT_TOP_IL || backward), "no such split top");
    static_assert(P <= max_radix, "arrays too small for this radix");
    constexpr Scalar fsign = Mode == SPLIT_TOP_IL ? -1 : +1;
    if (L::prefetch && (pf & PF_ALL)) {
      if (L::whole_lines && P == 4 && (pf & PF_LINES))
        body(P, Mode, M, in, ch, wa, e, tmp, chunk, fsign, PF_ALL | PF_LINES);
      else body(P, Mode, M, in, ch, wa, e, tmp, chunk, fsign, PF_ALL);
    } else {
      if (L::whole_lines && P == 4 && (pf & PF_LINES))
        body(P, Mode, M, in, ch, wa, e, tmp, chunk, fsign, PF_LINES);
      else body(P, Mode, M, in, ch, wa, e, tmp, chunk, fsign, 0);
    }
  }

  /* the kernel for radix p in mode SPLIT_TOP_IL */
  static ALWAYS_INLINE(void) call_il(int p, int M, const Vec* in, Vec* ch, const Scalar* wa, int pf)
  {
    if (p == 3) split_top<3, SPLIT_TOP_IL>(M, in, ch, wa, 0, 0, 0, pf);
    else if (p == 4) split_top<4, SPLIT_TOP_IL>(M, in, ch, wa, 0, 0, 0, pf);
    else split_top<5, SPLIT_TOP_IL>(M, in, ch, wa, 0, 0, 0, pf);
  }

  /* the kernel for radix p and mode, any of the three */
  static ALWAYS_INLINE(void) call(int p, int mode, int M, const Vec* in, Vec* ch, const Scalar* wa,
                                  const Vec* e, Vec* tmp, size_t chunk, int pf)
  {
    if (p == 3) call_mode<3>(mode, M, in, ch, wa, e, tmp, chunk, pf);
    else if (p == 4) call_mode<4>(mode, M, in, ch, wa, e, tmp, chunk, pf);
    else call_mode<5>(mode, M, in, ch, wa, e, tmp, chunk, pf);
  }

private:
  template <int P>
  static ALWAYS_INLINE(void) call_mode(int mode, int M, const Vec* in, Vec* ch, const Scalar* wa,
                                       const Vec* e, Vec* tmp, size_t chunk, int pf)
  {
    if (mode == SPLIT_TOP_IL) split_top<P, SPLIT_TOP_IL>(M, in, ch, wa, e, tmp, chunk, pf);
    else if (mode == SPLIT_TOP_PRE) split_top<P, SPLIT_TOP_PRE>(M, in, ch, wa, e, tmp, chunk, pf);
    else split_top<P, SPLIT_TOP_RPRE>(M, in, ch, wa, e, tmp, chunk, pf);
  }
};
} /* namespace */

#undef PASSF3_BFLY
#undef PASSF5_BFLY
#undef PF_PREFETCH
