/* The real pass of radix 4: Real4, and the macros of its butterflies at the edges of a row.
   instances.hpp instantiates its kernels.

   Contract: As for Real2 (radix_real_2_3.hpp).

   Needs: the layout (pffft_layout.hpp), the flags and PF_PREFETCH (pass_policy.hpp), the
   operations on two vectors per register (butterflies.hpp), M_SQRT2 and M_SQRT1_2 (sizes.hpp).
   split.hpp uses RADF4_FIRST and RADB4_FIRST too, and undefines them.

   License: see pffft_priv_impl.hpp. */

/*
  radf4 and radb4 with an even ido, one row k at a time.

  FFTPACK's radf4/radb4 loop over k three times: for i = 0, for the pairs
  (i-1, i) and, with ido even, for the last element. Each loop walks the
  whole arrays, so where a row is short, the pass reads and writes them
  two or three times: three times at ido = 4, 1.5 times at ido = 16 (f32).
  Real4::rowsf and rowsb do the three parts of a row before the next, with
  the same arithmetic, so the results are the same bits. Where the rows
  are long, the edge loops touch few lines, so Real4::bodyf and bodyb
  take these loops for rows of up to row_max_bytes: against
  1 KiB and 512 bytes, 2 KiB was up to 3.4% faster at 8192 and 16384
  points (EPYC 7763 and 9V45) and never consistently slower.

  On 64-bit Arm they take them only for passes over arrays of at least
  row_loop_min_bytes, 64 KiB, the L1 data cache of most of its cores:
  in the L1 they cost f32 real transforms 1 to 3.4% with clang
  (Neoverse N2 and V3, a MediaTek phone at 256 to 8192 points) and f64
  ones 1 to 5% on Apple's cores (they gained up to 3.2% there with gcc on
  f64 on the Neoverses, 1.7% on f32 on an Apple M2, 2.9% on the phone
  below 256 points), while beyond it they gained 2 to 10% on a Neoverse
  V3 with gcc and clang alike. On x86 they paid in the cache
  too (up to 11% with gcc on an EPYC 7763 at 64 to 512 points).
*/

/* the radf4 butterfly of element i = 0 of a row (Real4::rowsf and the
   plain loop of Real4::bodyf): c0..c3 are cc(0) of input blocks 0..3;
   o0 and o2 get ch(0) of output blocks 0 and 2, o1 and o3 ch(ido-1) of
   blocks 1 and 3. It declares a0..a3, tr1 and tr2 in the caller's block. */
#define RADF4_FIRST(c0, c1, c2, c3, o0, o1, o2, o3) \
  Reg a0 = c0, a1 = c1;                             \
  Reg a2 = c2, a3 = c3;                             \
  Reg tr1 = VADD(a1, a3);                           \
  Reg tr2 = VADD(a0, a2);                           \
  o1      = VSUB(a0, a2);                           \
  o2      = VSUB(a3, a1);                           \
  o0      = VADD(tr1, tr2);                         \
  o3      = VSUB(tr2, tr1)

/* the radb4 butterfly of element i = 0 of a row (Real4::rowsb and the
   plain loop of Real4::bodyb): a_ and c_ are cc(0) of input blocks 0
   and 2, b_ and d_ cc(ido-1) of blocks 3 and 1; o0..o3 get ch(0) of output
   blocks 0..3. It declares a, b, c and d in the caller's block, uses its
   constant two and sets its tr1..tr4. */
#define RADB4_FIRST(a_, b_, c_, d_, o0, o1, o2, o3) \
  Reg a = a_, b = b_;                               \
  Reg c = c_, d = d_;                               \
  tr3 = SVMUL(two, d);                              \
  tr2 = VADD(a, b);                                 \
  tr1 = VSUB(a, b);                                 \
  tr4 = SVMUL(two, c);                              \
  o0  = VADD(tr2, tr3);                             \
  o2  = VSUB(tr2, tr3);                             \
  o1  = VSUB(tr1, tr4);                             \
  o3  = VADD(tr1, tr4)

/* the radf4 butterfly of element i = ido-1 of a row, ido even (Real4::rowsf
   and the plain loop of Real4::bodyf): a_ and b_ are cc(ido-1) of input
   blocks 1 and 3, c_ and d_ of blocks 0 and 2; o0 and o2 get ch(ido-1) of
   output blocks 0 and 2, o1 and o3 ch(0) of blocks 1 and 3. It declares a,
   b, c, d, ti1 and tr1 in the caller's block and uses its minus_hsqt2. */
#define RADF4_LAST(a_, b_, c_, d_, o0, o1, o2, o3) \
  Reg a = a_, b = b_;                              \
  Reg c = c_, d = d_;                              \
  Reg ti1 = SVMUL(minus_hsqt2, VADD(a, b));        \
  Reg tr1 = SVMUL(minus_hsqt2, VSUB(b, a));        \
  o0      = VADD(tr1, c);                          \
  o2      = VSUB(c, tr1);                          \
  o1      = VSUB(ti1, d);                          \
  o3      = VADD(ti1, d)

/* the radb4 butterfly of element i = ido-1 of a row, ido even (Real4::rowsb
   and the plain loop of Real4::bodyb): a_ and b_ are cc(0) of input blocks
   1 and 3, c_ and d_ cc(ido-1) of blocks 0 and 2; o0..o3 get ch(ido-1) of
   output blocks 0..3. It declares a, b, c and d in the caller's block, sets
   its tr1, tr2, ti1 and ti2 and uses its minus_sqrt2. */
#define RADB4_LAST(a_, b_, c_, d_, o0, o1, o2, o3) \
  Reg c = c_, d = d_;                              \
  Reg a = a_, b = b_;                              \
  tr1 = VSUB(c, d);                                \
  tr2 = VADD(c, d);                                \
  ti1 = VADD(b, a);                                \
  ti2 = VSUB(b, a);                                \
  o0  = VADD(tr2, tr2);                            \
  o1  = SVMUL(minus_sqrt2, VSUB(ti1, tr1));        \
  o2  = VADD(ti2, ti2);                            \
  o3  = SVMUL(minus_sqrt2, VADD(ti1, tr1))

namespace {
/*
  The real radix-4 passes, forward and backward, a template of the layout
  L, as Real2: bodyf and bodyb pick the loop for the flags pf of the pass,
  radf4<F> and radb4<F> are the out-of-line kernels, which inline them with
  the flags F, and callf() and callb() pick the kernel for the pass. The
  kernels built are those that they can pick, instantiated in instances.hpp:

    <0>                    the plain loops, or for short rows the row-by-row
                           ones (rowsf, rowsb; see bodyf)
    <PF_ALL>               with the prefetches (L::prefetch)
    <PF_LINES>, + PF_ALL   whole-line stores (L::whole_lines)
    <PF_ROWS>, + PF_ALL    two rows per register (rows2f, rows2b; L::wide
                           and PFFFT_WIDE_REAL_ROWS)
*/
template <class L> struct Real4
{
  using Ops     = typename L::Ops;
  using Vec     = typename L::Vec;
  using Reg     = typename L::Reg;
  using Scalar  = typename L::Scalar;
  using WideVec = typename L::WideVec;
  /* whether the row kernels are built */
  static constexpr bool wide_rows = L::wide && PFFFT_WIDE_REAL_ROWS;
  /* bodyf and bodyb take the row-by-row loop for an even ido, if a row has at
     most row_max_bytes and the input of the pass at least row_loop_min_bytes
     (the comment above says why). Each of them has this test in its own `if`:
     Clang compiles the passes to larger code if an inline function returns the
     answer. */
  static constexpr size_t row_max_bytes = 2048;
#if defined(__aarch64__) || defined(_M_ARM64)
  static constexpr size_t row_loop_min_bytes = 64 * 1024;
#else
  static constexpr size_t row_loop_min_bytes = 0;
#endif
  /* the type of the kernels radf4<F> and radb4<F> */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1, const Scalar* wa2,
                      const Scalar* wa3);

  /* the butterfly of radf4 for the pair (i-1, i) of a row, pc = cc + 1 + k + i - 2:
     d0[0..1] are ch(i-1), ch(i) of output block 0, d2[0..1] those of block 2,
     d1[0..1] and d3[0..1] ch(ic-1), ch(ic) of blocks 1 and 3 (ic = ido - i). Each
     is stored as soon as it is computed (the three-loop pass stores into ch; the
     row-by-row loop into a local block o: d0, d1, d2, d3 = o, o+4, o+2, o+6) */
  static ALWAYS_INLINE(void) bflyf(const Vec* RESTRICT pc, int l1ido, int i,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, Vec* RESTRICT d0, Vec* RESTRICT d1,
                                   Vec* RESTRICT d2, Vec* RESTRICT d3)
  {
    Reg cr2 = pc[1 * l1ido + 0], ci2 = pc[1 * l1ido + 1];
    Reg wr = LD_PS1(wa1[i - 2]), wi = LD_PS1(wa1[i - 1]);
    VCPLXMULCONJ(cr2, ci2, wr, wi);
    Reg cr3 = pc[2 * l1ido + 0], ci3 = pc[2 * l1ido + 1];
    wr = LD_PS1(wa2[i - 2]);
    wi = LD_PS1(wa2[i - 1]);
    VCPLXMULCONJ(cr3, ci3, wr, wi);
    Reg cr4 = pc[3 * l1ido], ci4 = pc[3 * l1ido + 1];
    wr = LD_PS1(wa3[i - 2]);
    wi = LD_PS1(wa3[i - 1]);
    VCPLXMULCONJ(cr4, ci4, wr, wi);
    const Reg tr1 = VADD(cr2, cr4);
    const Reg tr4 = VSUB(cr4, cr2);
    const Reg tr2 = VADD(pc[0], cr3);
    const Reg tr3 = VSUB(pc[0], cr3);
    d0[0]         = VADD(tr1, tr2);
    d3[0]         = VSUB(tr2, tr1);
    const Reg ti1 = VADD(ci2, ci4);
    const Reg ti4 = VSUB(ci2, ci4);
    d2[0]         = VADD(ti4, tr3);
    d1[0]         = VSUB(tr3, ti4);
    const Reg ti2 = VADD(pc[1], ci3);
    const Reg ti3 = VSUB(pc[1], ci3);
    d0[1]         = VADD(ti1, ti2);
    d3[1]         = VSUB(ti1, ti2);
    d2[1]         = VADD(tr4, ti3);
    d1[1]         = VSUB(tr4, ti3);
  }

  /* radf4 for an even ido, row by row. Output block j of row k is
     s_j = ch + 4*k + j*ido; s_0 and s_2 fill from the front, s_1 and s_3
     (at ic = ido - i) from the back.
     vpl 0: the stores of each butterfly as they come. vpl 4 (16-byte vectors,
     ido % 4 == 0) or 2 (32-byte vectors): each block in whole 64-byte lines,
     one line per block per two pairs (vpl 4) or per pair (vpl 2), from the
     vector carried over from the step before (the first, s_0[0], s_2[0],
     s_1[ido-1] and s_3[ido-1], from i = 0), so that the last line ends with
     the row's last element. The lines are aligned where ch is and ido is a
     multiple of vpl. */
  static ALWAYS_INLINE(void) rowsf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int pf, const int vpl)
  {
    static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2; /* -sin(pi/4) = -1/sqrt(2) */
    /* here, not in the loops, where Clang makes other code of it */
    int       i;
    const int l1ido = l1 * ido;
    for (int k = 0; k < l1ido; k += ido) {
      Vec* RESTRICT s0 = ch + 4 * k;
      Vec* RESTRICT s1 = s0 + ido;
      Vec* RESTRICT s2 = s0 + 2 * ido;
      Vec* RESTRICT s3 = s0 + 3 * ido;
      Reg           o[8], q[8], x0, x1, x2, x3, y0, y1, y2, y3;
      {
        /* i = 0: s0[0], s2[0], s1[ido-1], s3[ido-1] */
        RADF4_FIRST(cc[k], cc[k + l1ido], cc[k + 2 * l1ido], cc[k + 3 * l1ido], x0, x1, x2, x3);
      }
      if (vpl == 4) {
        /* the lines s0[i-2 .. i+1], s2[i-2 .. i+1], s1[ic-2 .. ic+1], s3[ic-2 .. ic+1]
           from the pairs i and i+2 */
        for (i = 2; i < ido - 2; i += 4) {
          const int ic = ido - i;
          PF_PREFETCH(pf, s0 + i - 2, 1);
          PF_PREFETCH(pf, s2 + i - 2, 1);
          PF_PREFETCH(pf, s1 + ic - 2, -1);
          PF_PREFETCH(pf, s3 + ic - 2, -1);
          bflyf(cc + 1 + k + i - 2, l1ido, i, wa1, wa2, wa3, o, o + 4, o + 2, o + 6);
          bflyf(cc + 1 + k + i, l1ido, i + 2, wa1, wa2, wa3, q, q + 4, q + 2, q + 6);
          s0[i - 2]  = x0;
          s0[i - 1]  = o[0];
          s0[i]      = o[1];
          s0[i + 1]  = q[0];
          x0         = q[1];
          s2[i - 2]  = x2;
          s2[i - 1]  = o[2];
          s2[i]      = o[3];
          s2[i + 1]  = q[2];
          x2         = q[3];
          s1[ic - 2] = q[5];
          s1[ic - 1] = o[4];
          s1[ic]     = o[5];
          s1[ic + 1] = x1;
          x1         = q[4];
          s3[ic - 2] = q[7];
          s3[ic - 1] = o[6];
          s3[ic]     = o[7];
          s3[ic + 1] = x3;
          x3         = q[6];
        }
        /* the pair i = ido-2 (ic = 2), with the last elements */
        bflyf(cc + 1 + k + ido - 4, l1ido, ido - 2, wa1, wa2, wa3, o, o + 4, o + 2, o + 6);
      } else if (vpl == 2) {
        /* the lines s0[i-2 .. i-1], s2[i-2 .. i-1], s1[ic .. ic+1], s3[ic .. ic+1] */
        for (i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          PF_PREFETCH(pf, s0 + i - 2, 1);
          PF_PREFETCH(pf, s2 + i - 2, 1);
          PF_PREFETCH(pf, s1 + ic, -1);
          PF_PREFETCH(pf, s3 + ic, -1);
          bflyf(cc + 1 + k + i - 2, l1ido, i, wa1, wa2, wa3, o, o + 4, o + 2, o + 6);
          s0[i - 2]  = x0;
          s0[i - 1]  = o[0];
          x0         = o[1];
          s2[i - 2]  = x2;
          s2[i - 1]  = o[2];
          x2         = o[3];
          s1[ic]     = o[5];
          s1[ic + 1] = x1;
          x1         = o[4];
          s3[ic]     = o[7];
          s3[ic + 1] = x3;
          x3         = o[6];
        }
      } else {
        s0[0]       = x0;
        s2[0]       = x2;
        s1[ido - 1] = x1;
        s3[ido - 1] = x3;
        for (i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          PF_PREFETCH(pf, s0 + i - 1, 1);
          PF_PREFETCH(pf, s2 + i - 1, 1);
          PF_PREFETCH(pf, s1 + ic - 1, -1);
          PF_PREFETCH(pf, s3 + ic - 1, -1);
          bflyf(cc + 1 + k + i - 2, l1ido, i, wa1, wa2, wa3, o, o + 4, o + 2, o + 6);
          s0[i - 1]  = o[0];
          s3[ic - 1] = o[6];
          s2[i - 1]  = o[2];
          s1[ic - 1] = o[4];
          s0[i]      = o[1];
          s3[ic]     = o[7];
          s2[i]      = o[3];
          s1[ic]     = o[5];
        }
      }
      {
        /* i = ido-1: s0[ido-1], s2[ido-1], s1[0], s3[0] */
        RADF4_LAST(cc[ido - 1 + k + l1ido], cc[ido - 1 + k + 3 * l1ido], cc[ido - 1 + k],
                   cc[ido - 1 + k + 2 * l1ido], y0, y1, y2, y3);
      }
      if (vpl == 4) {
        s0[ido - 4] = x0;
        s0[ido - 3] = o[0];
        s0[ido - 2] = o[1];
        s0[ido - 1] = y0;
        s2[ido - 4] = x2;
        s2[ido - 3] = o[2];
        s2[ido - 2] = o[3];
        s2[ido - 1] = y2;
        s1[0]       = y1;
        s1[1]       = o[4];
        s1[2]       = o[5];
        s1[3]       = x1;
        s3[0]       = y3;
        s3[1]       = o[6];
        s3[2]       = o[7];
        s3[3]       = x3;
      } else if (vpl == 2) {
        s0[ido - 2] = x0;
        s0[ido - 1] = y0;
        s2[ido - 2] = x2;
        s2[ido - 1] = y2;
        s1[0]       = y1;
        s1[1]       = x1;
        s3[0]       = y3;
        s3[1]       = x3;
      } else {
        s0[ido - 1] = y0;
        s2[ido - 1] = y2;
        s1[0]       = y1;
        s3[0]       = y3;
      }
    }
  }

  /* bodyf for an even ido > 2 and an even l1: rows k and k+1 at a time,
     the pairs (i-1, i) of both in each register (see L::wide), the first and
     the last element of each row four-lane, with RADF4_FIRST and RADF4_LAST as
     rowsf does them. Row k+1 lies ido vectors after row k in cc and
     4*ido after it in ch. */
  static ALWAYS_INLINE(void) rows2f(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                    const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                    const Scalar* RESTRICT wa3, const int pf)
  {
    static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2; /* -sin(pi/4) = -1/sqrt(2) */
    const int           l1ido       = l1 * ido;
    for (int k = 0; k < l1ido; k += 2 * ido) {
      /* output block j of row k at s + j*ido, of row k+1 at s + (j+4)*ido */
      Vec* RESTRICT s = ch + 4 * k;
      /* input blocks 0, 1 at b0, b0 + l1ido; 2, 3 at b2, b2 + l1ido */
      const Vec *b0 = cc + 1 + k, *b2 = b0 + 2 * l1ido;
      /* output blocks 0 and 2 at i-1, 1 and 3 at ic-1, ic = ido - i */
      Vec *f0 = s + 1, *f2 = s + 2 * ido + 1;
      Vec *r1 = s + 2 * ido - 3, *r3 = s + 4 * ido - 3;
      for (int r = 0; r < 2; ++r) {
        const Vec* p = cc + k + r * ido; /* not c: RADF4_LAST declares one */
        Vec*       o = s + 4 * r * ido;
        RADF4_FIRST(p[0], p[l1ido], p[2 * l1ido], p[3 * l1ido], o[0], o[2 * ido - 1], o[2 * ido],
                    o[4 * ido - 1]);
      }
      for (int i = 2; i < ido; i += 2, b0 += 2, b2 += 2, f0 += 2, f2 += 2, r1 -= 2, r3 -= 2) {
        PF_PREFETCH(pf, f0, 1);
        PF_PREFETCH(pf, f0 + 4 * ido, 1);
        PF_PREFETCH(pf, f2, 1);
        PF_PREFETCH(pf, f2 + 4 * ido, 1);
        PF_PREFETCH(pf, r1, -1);
        PF_PREFETCH(pf, r1 + 4 * ido, -1);
        PF_PREFETCH(pf, r3, -1);
        PF_PREFETCH(pf, r3 + 4 * ido, -1);
        /* bflyf */
        WideVec cr2 = YLOAD2(b0 + l1ido, b0 + l1ido + ido);
        WideVec ci2 = YLOAD2(b0 + l1ido + 1, b0 + l1ido + ido + 1);
        WideVec wr = YSET1(wa1 + i - 2), wi = YSET1(wa1 + i - 1);
        YCPLXMULCONJ(cr2, ci2, wr, wi);
        WideVec cr3 = YLOAD2(b2, b2 + ido);
        WideVec ci3 = YLOAD2(b2 + 1, b2 + ido + 1);
        wr          = YSET1(wa2 + i - 2);
        wi          = YSET1(wa2 + i - 1);
        YCPLXMULCONJ(cr3, ci3, wr, wi);
        WideVec cr4 = YLOAD2(b2 + l1ido, b2 + l1ido + ido);
        WideVec ci4 = YLOAD2(b2 + l1ido + 1, b2 + l1ido + ido + 1);
        wr          = YSET1(wa3 + i - 2);
        wi          = YSET1(wa3 + i - 1);
        YCPLXMULCONJ(cr4, ci4, wr, wi);
        const WideVec xr0 = YLOAD2(b0, b0 + ido);
        const WideVec xi0 = YLOAD2(b0 + 1, b0 + ido + 1);
        const WideVec tr1 = YADD(cr2, cr4);
        const WideVec tr4 = YSUB(cr4, cr2);
        const WideVec tr2 = YADD(xr0, cr3);
        const WideVec tr3 = YSUB(xr0, cr3);
        YSTORE2(f0, f0 + 4 * ido, YADD(tr1, tr2));
        YSTORE2(r3, r3 + 4 * ido, YSUB(tr2, tr1));
        const WideVec ti1 = YADD(ci2, ci4);
        const WideVec ti4 = YSUB(ci2, ci4);
        YSTORE2(f2, f2 + 4 * ido, YADD(ti4, tr3));
        YSTORE2(r1, r1 + 4 * ido, YSUB(tr3, ti4));
        const WideVec ti2 = YADD(xi0, ci3);
        const WideVec ti3 = YSUB(xi0, ci3);
        YSTORE2(f0 + 1, f0 + 4 * ido + 1, YADD(ti1, ti2));
        YSTORE2(r3 + 1, r3 + 4 * ido + 1, YSUB(ti1, ti2));
        YSTORE2(f2 + 1, f2 + 4 * ido + 1, YADD(tr4, ti3));
        YSTORE2(r1 + 1, r1 + 4 * ido + 1, YSUB(tr4, ti3));
        Y_KEEP(b0);
        Y_KEEP(b2);
        Y_KEEP(f0);
        Y_KEEP(f2);
        Y_KEEP(r1);
        Y_KEEP(r3);
      }
      for (int r = 0; r < 2; ++r) {
        const Vec* p = cc + k + r * ido;
        Vec*       o = s + 4 * r * ido;
        RADF4_LAST(p[ido - 1 + l1ido], p[ido - 1 + 3 * l1ido], p[ido - 1], p[ido - 1 + 2 * l1ido],
                   o[ido - 1], o[ido], o[3 * ido - 1], o[3 * ido]);
      }
    }
  }

  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int pf)
  {
    static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2; /* -sin(pi/4) = -1/sqrt(2) */
    const int           l1ido       = l1 * ido;
    if constexpr (wide_rows) {
      if ((pf & PF_ROWS) && ido % 2 == 0 && ido > 2 && l1 % 2 == 0) {
        rows2f(ido, l1, cc, ch, wa1, wa2, wa3, pf);
        return;
      }
    }
    if (ido % 2 == 0 && (pf & PF_LINES)) {
      if (sizeof(Vec) == 16 && ido % 4 == 0) rowsf(ido, l1, cc, ch, wa1, wa2, wa3, pf, 4);
      else if (sizeof(Vec) == 32) rowsf(ido, l1, cc, ch, wa1, wa2, wa3, pf, 2);
      else rowsf(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
      return;
    }
    if (ido % 2 == 0 && (size_t) ido * sizeof(Vec) <= row_max_bytes &&
        (row_loop_min_bytes == 0 || (size_t) 4 * l1 * ido * sizeof(Vec) >= row_loop_min_bytes))
    {
      rowsf(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
      return;
    }
    {
      const Vec* RESTRICT cc_    = cc;
      const Vec* RESTRICT cc_end = cc + l1ido;
      Vec* RESTRICT       ch_    = ch;
      while (cc < cc_end) {
        /* this loop represents between 25% and 40% of total radf4 cost ! */
        RADF4_FIRST(cc[0], cc[l1ido], cc[2 * l1ido], cc[3 * l1ido], ch[0], ch[2 * ido - 1],
                    ch[2 * ido], ch[4 * ido - 1]);
        cc += ido;
        ch += 4 * ido;
      }
      cc = cc_;
      ch = ch_;
    }
    if (ido < 2) return;
    if (ido == 3) {
      /* Fast path: inner loop executes exactly once with i=2, ic=ido-i=1 */
      /* 3, not ido: MSVC would compute the offsets from ido at every step */
      for (int k = 0; k < l1ido; k += 3) {
        bflyf(cc + 1 + k, l1ido, 2, wa1, wa2, wa3, ch + 1 + 4 * k, ch + 4 * k + 3,
              ch + 1 + 4 * k + 6, ch + 4 * k + 9);
      }
      return;
    }
    if (ido != 2) {
      for (int k = 0; k < l1ido; k += ido) {
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          PF_PREFETCH(pf, ch + i - 1 + 4 * k, 1);
          PF_PREFETCH(pf, ch + i - 1 + 4 * k + 2 * ido, 1);
          PF_PREFETCH(pf, ch + ic - 1 + 4 * k + 1 * ido, -1);
          PF_PREFETCH(pf, ch + ic - 1 + 4 * k + 3 * ido, -1);
          bflyf(cc + 1 + k + i - 2, l1ido, i, wa1, wa2, wa3, ch + i - 1 + 4 * k,
                ch + ic - 1 + 4 * k + 1 * ido, ch + i - 1 + 4 * k + 2 * ido,
                ch + ic - 1 + 4 * k + 3 * ido);
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < l1ido; k += ido) {
      RADF4_LAST(cc[ido - 1 + k + l1ido], cc[ido - 1 + k + 3 * l1ido], cc[ido - 1 + k],
                 cc[ido - 1 + k + 2 * l1ido], ch[ido - 1 + 4 * k], ch[4 * k + 1 * ido],
                 ch[ido - 1 + 4 * k + 2 * ido], ch[4 * k + 3 * ido]);
    }
  }

  /* the butterfly of radb4 for the pair (i-1, i) of row k, pc = cc - 1 + 4*k:
     d[j*ds], d[j*ds + 1] are ch(i-1), ch(i) of output block j, each stored as
     soon as it is computed (into ch, or a local block o with ds = 2) */
  static ALWAYS_INLINE(void) bflyb(const Vec* RESTRICT pc, int ido, int i,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, Vec* RESTRICT d, int ds)
  {
    const Reg tr1 = VSUB(pc[i], pc[4 * ido - i]);
    const Reg tr2 = VADD(pc[i], pc[4 * ido - i]);
    const Reg ti4 = VSUB(pc[2 * ido + i], pc[2 * ido - i]);
    const Reg tr3 = VADD(pc[2 * ido + i], pc[2 * ido - i]);
    d[0]          = VADD(tr2, tr3);
    Reg       cr3 = VSUB(tr2, tr3);
    const Reg ti3 = VSUB(pc[2 * ido + i + 1], pc[2 * ido - i + 1]);
    const Reg tr4 = VADD(pc[2 * ido + i + 1], pc[2 * ido - i + 1]);
    Reg       cr2 = VSUB(tr1, tr4);
    Reg       cr4 = VADD(tr1, tr4);
    const Reg ti1 = VADD(pc[i + 1], pc[4 * ido - i + 1]);
    const Reg ti2 = VSUB(pc[i + 1], pc[4 * ido - i + 1]);
    d[1]          = VADD(ti2, ti3);
    Reg ci3       = VSUB(ti2, ti3);
    Reg ci2       = VADD(ti1, ti4);
    Reg ci4       = VSUB(ti1, ti4);
    VCPLXMUL(cr2, ci2, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
    d[ds]     = cr2;
    d[ds + 1] = ci2;
    VCPLXMUL(cr3, ci3, LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]));
    d[2 * ds]     = cr3;
    d[2 * ds + 1] = ci3;
    VCPLXMUL(cr4, ci4, LD_PS1(wa3[i - 2]), LD_PS1(wa3[i - 1]));
    d[3 * ds]     = cr4;
    d[3 * ds + 1] = ci4;
  }

  /* radb4 for an even ido, row by row. Output block j of row k is
     s_j = ch + k + j*l1ido; all four fill from the front. vpl as for
     rowsf: each block in whole lines, the first vector from i = 0,
     the last line ending with the row's last element. */
  static ALWAYS_INLINE(void) rowsb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int pf, const int vpl)
  {
    static const Scalar minus_sqrt2 = (Scalar) -M_SQRT2; /* -2*sin(pi/4) = -sqrt(2) */
    static const Scalar two         = 2;
    /* here, not in the loops, where Clang makes other code of it */
    int       i;
    const int l1ido = l1 * ido;
    for (int k = 0; k < l1ido; k += ido) {
      const Vec* RESTRICT pc = cc - 1 + 4 * k;
      Vec* RESTRICT       s0 = ch + k;
      Vec* RESTRICT       s1 = s0 + l1ido;
      Vec* RESTRICT       s2 = s0 + 2 * l1ido;
      Vec* RESTRICT       s3 = s0 + 3 * l1ido;
      Reg                 o[8], q[8], x0, x1, x2, x3, y0, y1, y2, y3;
      {
        /* i = 0 */
        Reg tr1, tr2, tr3, tr4;
        RADB4_FIRST(cc[4 * k], cc[4 * k + 4 * ido - 1], cc[4 * k + 2 * ido],
                    cc[4 * k + 2 * ido - 1], x0, x1, x2, x3);
      }
      if (vpl == 4) {
        for (i = 2; i < ido - 2; i += 4) {
          PF_PREFETCH(pf, s0 + i - 2, 1);
          PF_PREFETCH(pf, s1 + i - 2, 1);
          PF_PREFETCH(pf, s2 + i - 2, 1);
          PF_PREFETCH(pf, s3 + i - 2, 1);
          bflyb(pc, ido, i, wa1, wa2, wa3, o, 2);
          bflyb(pc, ido, i + 2, wa1, wa2, wa3, q, 2);
          s0[i - 2] = x0;
          s0[i - 1] = o[0];
          s0[i]     = o[1];
          s0[i + 1] = q[0];
          x0        = q[1];
          s1[i - 2] = x1;
          s1[i - 1] = o[2];
          s1[i]     = o[3];
          s1[i + 1] = q[2];
          x1        = q[3];
          s2[i - 2] = x2;
          s2[i - 1] = o[4];
          s2[i]     = o[5];
          s2[i + 1] = q[4];
          x2        = q[5];
          s3[i - 2] = x3;
          s3[i - 1] = o[6];
          s3[i]     = o[7];
          s3[i + 1] = q[6];
          x3        = q[7];
        }
        bflyb(pc, ido, ido - 2, wa1, wa2, wa3, o, 2);
      } else if (vpl == 2) {
        for (i = 2; i < ido; i += 2) {
          PF_PREFETCH(pf, s0 + i - 2, 1);
          PF_PREFETCH(pf, s1 + i - 2, 1);
          PF_PREFETCH(pf, s2 + i - 2, 1);
          PF_PREFETCH(pf, s3 + i - 2, 1);
          bflyb(pc, ido, i, wa1, wa2, wa3, o, 2);
          s0[i - 2] = x0;
          s0[i - 1] = o[0];
          x0        = o[1];
          s1[i - 2] = x1;
          s1[i - 1] = o[2];
          x1        = o[3];
          s2[i - 2] = x2;
          s2[i - 1] = o[4];
          x2        = o[5];
          s3[i - 2] = x3;
          s3[i - 1] = o[6];
          x3        = o[7];
        }
      } else {
        s0[0] = x0;
        s1[0] = x1;
        s2[0] = x2;
        s3[0] = x3;
        for (i = 2; i < ido; i += 2) {
          PF_PREFETCH(pf, s0 + i - 1, 1);
          PF_PREFETCH(pf, s1 + i - 1, 1);
          PF_PREFETCH(pf, s2 + i - 1, 1);
          PF_PREFETCH(pf, s3 + i - 1, 1);
          bflyb(pc, ido, i, wa1, wa2, wa3, o, 2);
          s0[i - 1] = o[0];
          s0[i]     = o[1];
          s1[i - 1] = o[2];
          s1[i]     = o[3];
          s2[i - 1] = o[4];
          s2[i]     = o[5];
          s3[i - 1] = o[6];
          s3[i]     = o[7];
        }
      }
      {
        /* i = ido-1 */
        const int i0 = 4 * k + ido;
        Reg       tr1, tr2, ti1, ti2;
        RADB4_LAST(cc[i0 + 0], cc[i0 + 2 * ido + 0], cc[i0 - 1], cc[i0 + 2 * ido - 1], y0, y1, y2,
                   y3);
      }
      if (vpl == 4) {
        s0[ido - 4] = x0;
        s0[ido - 3] = o[0];
        s0[ido - 2] = o[1];
        s0[ido - 1] = y0;
        s1[ido - 4] = x1;
        s1[ido - 3] = o[2];
        s1[ido - 2] = o[3];
        s1[ido - 1] = y1;
        s2[ido - 4] = x2;
        s2[ido - 3] = o[4];
        s2[ido - 2] = o[5];
        s2[ido - 1] = y2;
        s3[ido - 4] = x3;
        s3[ido - 3] = o[6];
        s3[ido - 2] = o[7];
        s3[ido - 1] = y3;
      } else if (vpl == 2) {
        s0[ido - 2] = x0;
        s0[ido - 1] = y0;
        s1[ido - 2] = x1;
        s1[ido - 1] = y1;
        s2[ido - 2] = x2;
        s2[ido - 1] = y2;
        s3[ido - 2] = x3;
        s3[ido - 1] = y3;
      } else {
        s0[ido - 1] = y0;
        s1[ido - 1] = y1;
        s2[ido - 1] = y2;
        s3[ido - 1] = y3;
      }
    }
  }

  /* bodyb for an even ido > 2 and an even l1: rows k and k+1 at a time,
     the pairs (i-1, i) of both in each register (see L::wide), the first and
     the last element of each row four-lane, with RADB4_FIRST and RADB4_LAST as
     rowsb does them. Row k+1 lies 4*ido vectors after row k in cc and
     ido after it in ch. */
  static ALWAYS_INLINE(void) rows2b(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                    const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                    const Scalar* RESTRICT wa3, const int pf)
  {
    static const Scalar minus_sqrt2 = (Scalar) -M_SQRT2; /* -2*sin(pi/4) = -sqrt(2) */
    static const Scalar two         = 2;
    /* YCPLXMUL_FSIGN as VCPLXMUL with the twiddles as they are */
    const Scalar fsign = +1;
    const int    l1ido = l1 * ido;
    for (int k = 0; k < l1ido; k += 2 * ido) {
      /* bflyb reads pc[i], pc[2*ido + i] (from the front) and
         pc[4*ido - i], pc[2*ido - i] (from the back), pc = cc - 1 + 4*k */
      const Vec* pc = cc - 1 + 4 * k;
      const Vec *fa = pc + 2, *fb = pc + 2 * ido + 2;
      const Vec *rc = pc + 4 * ido - 2, *rd = pc + 2 * ido - 2;
      /* output block j of row k at ch + k + j*l1ido, of row k+1 at + ido; i - 1 = 1 */
      Vec *o0 = ch + k + 1, *o1 = o0 + l1ido, *o2 = o0 + 2 * l1ido, *o3 = o0 + 3 * l1ido;
      for (int r = 0; r < 2; ++r) {
        const Vec* p = cc + 4 * (k + r * ido);
        Vec*       o = ch + k + r * ido;
        Reg        tr1, tr2, tr3, tr4;
        RADB4_FIRST(p[0], p[4 * ido - 1], p[2 * ido], p[2 * ido - 1], o[0], o[l1ido], o[2 * l1ido],
                    o[3 * l1ido]);
      }
      for (int i  = 2; i < ido;
           i += 2, fa += 2, fb += 2, rc -= 2, rd -= 2, o0 += 2, o1 += 2, o2 += 2, o3 += 2)
      {
        PF_PREFETCH(pf, o0, 1);
        PF_PREFETCH(pf, o0 + ido, 1);
        PF_PREFETCH(pf, o1, 1);
        PF_PREFETCH(pf, o1 + ido, 1);
        PF_PREFETCH(pf, o2, 1);
        PF_PREFETCH(pf, o2 + ido, 1);
        PF_PREFETCH(pf, o3, 1);
        PF_PREFETCH(pf, o3 + ido, 1);
        const WideVec a0 = YLOAD2(fa, fa + 4 * ido), a1 = YLOAD2(fa + 1, fa + 4 * ido + 1);
        const WideVec b0 = YLOAD2(fb, fb + 4 * ido), b1 = YLOAD2(fb + 1, fb + 4 * ido + 1);
        const WideVec c0 = YLOAD2(rc, rc + 4 * ido), c1 = YLOAD2(rc + 1, rc + 4 * ido + 1);
        const WideVec d0 = YLOAD2(rd, rd + 4 * ido), d1 = YLOAD2(rd + 1, rd + 4 * ido + 1);
        /* bflyb */
        const WideVec tr1 = YSUB(a0, c0);
        const WideVec tr2 = YADD(a0, c0);
        const WideVec ti4 = YSUB(b0, d0);
        const WideVec tr3 = YADD(b0, d0);
        YSTORE2(o0, o0 + ido, YADD(tr2, tr3));
        WideVec       cr3 = YSUB(tr2, tr3);
        const WideVec ti3 = YSUB(b1, d1);
        const WideVec tr4 = YADD(b1, d1);
        WideVec       cr2 = YSUB(tr1, tr4);
        WideVec       cr4 = YADD(tr1, tr4);
        const WideVec ti1 = YADD(a1, c1);
        const WideVec ti2 = YSUB(a1, c1);
        YSTORE2(o0 + 1, o0 + ido + 1, YADD(ti2, ti3));
        WideVec ci3 = YSUB(ti2, ti3);
        WideVec ci2 = YADD(ti1, ti4);
        WideVec ci4 = YSUB(ti1, ti4);
        WideVec wr = YSET1(wa1 + i - 2), wi = YSET1(wa1 + i - 1);
        YCPLXMUL_FSIGN(cr2, ci2, wr, wi);
        YSTORE2(o1, o1 + ido, cr2);
        YSTORE2(o1 + 1, o1 + ido + 1, ci2);
        wr = YSET1(wa2 + i - 2);
        wi = YSET1(wa2 + i - 1);
        YCPLXMUL_FSIGN(cr3, ci3, wr, wi);
        YSTORE2(o2, o2 + ido, cr3);
        YSTORE2(o2 + 1, o2 + ido + 1, ci3);
        wr = YSET1(wa3 + i - 2);
        wi = YSET1(wa3 + i - 1);
        YCPLXMUL_FSIGN(cr4, ci4, wr, wi);
        YSTORE2(o3, o3 + ido, cr4);
        YSTORE2(o3 + 1, o3 + ido + 1, ci4);
        Y_KEEP(fa);
        Y_KEEP(fb);
        Y_KEEP(rc);
        Y_KEEP(rd);
        Y_KEEP(o0);
        Y_KEEP(o1);
        Y_KEEP(o2);
        Y_KEEP(o3);
      }
      for (int r = 0; r < 2; ++r) {
        const int i0 = 4 * (k + r * ido) + ido;
        Vec*      o  = ch + k + r * ido;
        Reg       tr1, tr2, ti1, ti2;
        RADB4_LAST(cc[i0 + 0], cc[i0 + 2 * ido + 0], cc[i0 - 1], cc[i0 + 2 * ido - 1], o[ido - 1],
                   o[ido - 1 + l1ido], o[ido - 1 + 2 * l1ido], o[ido - 1 + 3 * l1ido]);
      }
    }
  }

  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int pf)
  {
    static const Scalar minus_sqrt2 = (Scalar) -M_SQRT2; /* -2*sin(pi/4) = -sqrt(2) */
    static const Scalar two         = 2;
    const int           l1ido       = l1 * ido;
    if constexpr (wide_rows) {
      if ((pf & PF_ROWS) && ido % 2 == 0 && ido > 2 && l1 % 2 == 0) {
        rows2b(ido, l1, cc, ch, wa1, wa2, wa3, pf);
        return;
      }
    }
    if (ido % 2 == 0 && (pf & PF_LINES)) {
      if (sizeof(Vec) == 16 && ido % 4 == 0) rowsb(ido, l1, cc, ch, wa1, wa2, wa3, pf, 4);
      else if (sizeof(Vec) == 32) rowsb(ido, l1, cc, ch, wa1, wa2, wa3, pf, 2);
      else rowsb(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
      return;
    }
    if (ido % 2 == 0 && (size_t) ido * sizeof(Vec) <= row_max_bytes &&
        (row_loop_min_bytes == 0 || (size_t) 4 * l1 * ido * sizeof(Vec) >= row_loop_min_bytes))
    {
      rowsb(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
      return;
    }
    {
      const Vec* RESTRICT cc_    = cc;
      const Vec* RESTRICT ch_end = ch + l1ido;
      Vec*                ch_    = ch;
      while (ch < ch_end) {
        Reg tr1, tr2, tr3, tr4;
        RADB4_FIRST(cc[0], cc[4 * ido - 1], cc[2 * ido], cc[2 * ido - 1], ch[0 * l1ido],
                    ch[1 * l1ido], ch[2 * l1ido], ch[3 * l1ido]);
        cc += 4 * ido;
        ch += ido;
      }
      cc = cc_;
      ch = ch_;
    }
    if (ido < 2) return;
    if (ido == 3) {
      /* Fast path: inner loop executes exactly once with i=2, ic=ido-i=1 */
      /* 3, not ido: MSVC would compute the offsets from ido at every step */
      for (int k = 0; k < l1ido; k += 3) {
        bflyb(cc - 1 + 4 * k, 3, 2, wa1, wa2, wa3, ch + k + 1, l1ido);
      }
      return;
    }
    if (ido != 2) {
      for (int k = 0; k < l1ido; k += ido) {
        const Vec* RESTRICT pc = cc - 1 + 4 * k;
        Vec* RESTRICT       ph = ch + k + 1;
        for (int i = 2; i < ido; i += 2, ph += 2) {
          PF_PREFETCH(pf, ph, 1);
          PF_PREFETCH(pf, ph + l1ido, 1);
          PF_PREFETCH(pf, ph + 2 * l1ido, 1);
          PF_PREFETCH(pf, ph + 3 * l1ido, 1);
          bflyb(pc, ido, i, wa1, wa2, wa3, ph, l1ido);
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < l1ido; k += ido) {
      const int i0 = 4 * k + ido;
      Reg       tr1, tr2, ti1, ti2;
      RADB4_LAST(cc[i0 + 0], cc[i0 + 2 * ido + 0], cc[i0 - 1], cc[i0 + 2 * ido - 1],
                 ch[ido - 1 + k + 0 * l1ido], ch[ido - 1 + k + 1 * l1ido],
                 ch[ido - 1 + k + 2 * l1ido], ch[ido - 1 + k + 3 * l1ido]);
    }
  }

  template <int F>
  static NEVER_INLINE(void) radf4(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                  const Scalar* RESTRICT wa3)
  {
    bodyf(ido, l1, cc, ch, wa1, wa2, wa3, F);
  }
  template <int F>
  static NEVER_INLINE(void) radb4(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                  const Scalar* RESTRICT wa3)
  {
    bodyb(ido, l1, cc, ch, wa1, wa2, wa3, F);
  }

  /* the forward (backward) kernel for the pass: where pf has PF_ROWS without
     PF_LINES and the pass has two rows to pair (ido even and > 2, l1 even),
     the row kernel, if it is built; else the ordinary loop, with whole-line
     stores if pf has PF_LINES. Each with the prefetches if pf has PF_ALL,
     where they are built. The order of the tests is that of Cplx4::call, on
     the same ido and l1 that the kernel gets. */
  static ALWAYS_INLINE(void) callf(int pf, int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2,
                                   const Scalar* wa3)
  {
    call<true>(pf, ido, l1, cc, ch, wa1, wa2, wa3);
  }
  static ALWAYS_INLINE(void) callb(int pf, int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2,
                                   const Scalar* wa3)
  {
    call<false>(pf, ido, l1, cc, ch, wa1, wa2, wa3);
  }

private:
  /* callf() or callb(). Their branches end in one place (else, no early
     returns): with returns gcc makes some of its callers about 40
     instructions longer. */
  template <bool Forward>
  static ALWAYS_INLINE(void) call(int pf, int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3)
  {
    if constexpr (wide_rows) {
      if ((pf & (PF_ROWS | PF_LINES)) == PF_ROWS && ido % 2 == 0 && ido > 2 && l1 % 2 == 0) {
        call_pf<Forward, PF_ROWS>(pf, ido, l1, cc, ch, wa1, wa2, wa3);
      } else {
        call_ln<Forward>(pf, ido, l1, cc, ch, wa1, wa2, wa3);
      }
    } else {
      call_ln<Forward>(pf, ido, l1, cc, ch, wa1, wa2, wa3);
    }
  }
  /* with whole-line stores if pf has PF_LINES and the layout stores whole
     lines */
  template <bool Forward>
  static ALWAYS_INLINE(void) call_ln(int pf, int ido, int l1, const Vec* RESTRICT cc,
                                     Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2,
                                     const Scalar* wa3)
  {
    if constexpr (L::whole_lines) {
      if (pf & PF_LINES) call_pf<Forward, PF_LINES>(pf, ido, l1, cc, ch, wa1, wa2, wa3);
      else call_pf<Forward, 0>(pf, ido, l1, cc, ch, wa1, wa2, wa3);
    } else {
      call_pf<Forward, 0>(pf, ido, l1, cc, ch, wa1, wa2, wa3);
    }
  }
  /* the kernel <Base | PF_ALL> if pf has PF_ALL and the layout prefetches,
     else <Base> */
  template <bool Forward, int Base>
  static ALWAYS_INLINE(void) call_pf([[maybe_unused]] int pf, int ido, int l1,
                                     const Vec* RESTRICT cc, Vec* RESTRICT ch, const Scalar* wa1,
                                     const Scalar* wa2, const Scalar* wa3)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) run<Forward, Base | PF_ALL>(ido, l1, cc, ch, wa1, wa2, wa3);
      else run<Forward, Base>(ido, l1, cc, ch, wa1, wa2, wa3);
    } else {
      run<Forward, Base>(ido, l1, cc, ch, wa1, wa2, wa3);
    }
  }
  /* radf4<F> or radb4<F> */
  template <bool Forward, int F>
  static ALWAYS_INLINE(void) run(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                 const Scalar* wa1, const Scalar* wa2, const Scalar* wa3)
  {
    if constexpr (Forward) radf4<F>(ido, l1, cc, ch, wa1, wa2, wa3);
    else radb4<F>(ido, l1, cc, ch, wa1, wa2, wa3);
  }
};
} /* namespace */

#undef RADF4_LAST
#undef RADB4_LAST
