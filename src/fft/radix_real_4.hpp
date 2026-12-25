/* The real pass of radix 4: Real4, and the macros of its butterflies at the ends of a row.
   instances.hpp instantiates its kernels.

   Contract: As for Real2 (radix_real_2_3.hpp).

   Needs: the layout (pffft_layout.hpp), the flags and PF_PREFETCH (pass_policy.hpp), the
   operations on two vectors per register (butterflies.hpp), M_SQRT2 and M_SQRT1_2 (sizes.hpp).
   split.hpp uses RADF4_FIRST and RADB4_FIRST too, and undefines them.

   License: see pffft_priv_impl.hpp. */

/*
  radf4 and radb4 with an even ido, one block k at a time.

  FFTPACK's radf4/radb4 loop over k three times: for i = 0, for the pairs
  (i-1, i) and, with ido even, for the last element. Each loop walks the
  whole arrays, so where a row is short, the pass reads and writes them
  two or three times: three times at ido = 4, 1.5 times at ido = 16 (f32).
  Real4::rowsf and rowsb do the three parts for block k before those for
  block k+1, with the same arithmetic, so the results are the same bits. Where the rows
  are long, the edge loops touch few lines, so Real4::bodyf and bodyb
  take these loops for rows of up to row_max_bytes: against
  1 KiB and 512 bytes, 2 KiB was up to 3.4% faster at 8192 and 16384
  points (EPYC 7763 and 9V45) and never consistently slower.

  On 64-bit Arm they take them only for passes over arrays of at least
  block_loop_min_bytes, 64 KiB, the L1 data cache of most of its cores:
  in the L1 they cost f32 real transforms 1 to 3.4% with clang
  (Neoverse N2 and V3, a MediaTek phone at 256 to 8192 points) and f64
  ones 1 to 5% on Apple's cores (they gained up to 3.2% there with gcc on
  f64 on the Neoverses, 1.7% on f32 on an Apple M2, 2.9% on the phone
  below 256 points), while beyond it they gained 2 to 10% on a Neoverse
  V3 with gcc and clang alike. On x86 they paid in the cache
  too (up to 11% with gcc on an EPYC 7763 at 64 to 512 points).
*/

/* the radf4 butterfly of element i = 0 of a row (Real4::rowsf and the
   plain loop of Real4::bodyf): c0..c3 are cc(0) of the legs 0..3;
   o0 and o2 get ch(0) of the rows 0 and 2 of the block, o1 and o3 ch(ido-1) of
   the rows 1 and 3. It declares a0..a3, tr1 and tr2 in the caller's block. */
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
   plain loop of Real4::bodyb): a_ and c_ are cc(0) of the rows 0
   and 2 of the block, b_ and d_ cc(ido-1) of the rows 3 and 1; o0..o3 get ch(0)
   of the legs 0..3. It declares a, b, c and d in the caller's block, uses its
   constant two and sets its tr1..tr4, which the caller declares. */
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
   and the plain loop of Real4::bodyf): a_ and b_ are cc(ido-1) of the
   legs 1 and 3, c_ and d_ of the legs 0 and 2; o0 and o2 get ch(ido-1) of
   the rows 0 and 2 of the block, o1 and o3 ch(0) of the rows 1 and 3. It declares a,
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
   and the plain loop of Real4::bodyb): a_ and b_ are cc(0) of the rows
   1 and 3 of the block, c_ and d_ cc(ido-1) of the rows 0 and 2; o0..o3 get
   ch(ido-1) of the legs 0..3. It declares a, b, c, d, tr1, tr2, ti1 and ti2 in the
   caller's block and uses its minus_sqrt2. */
#define RADB4_LAST(a_, b_, c_, d_, o0, o1, o2, o3) \
  Reg c = c_, d = d_;                              \
  Reg a = a_, b = b_;                              \
  Reg tr1 = VSUB(c, d);                            \
  Reg tr2 = VADD(c, d);                            \
  Reg ti1 = VADD(b, a);                            \
  Reg ti2 = VSUB(b, a);                            \
  o0      = VADD(tr2, tr2);                        \
  o1      = SVMUL(minus_sqrt2, VSUB(ti1, tr1));    \
  o2      = VADD(ti2, ti2);                        \
  o3      = SVMUL(minus_sqrt2, VADD(ti1, tr1))

namespace {
/*
  The real radix-4 passes, forward and backward, a template of the layout
  L, as Real2: bodyf and bodyb pick the loop for the flags pf of the pass,
  radf4<F> and radb4<F> are the out-of-line kernels, which inline them with
  the flags F, and callf() and callb() pick the kernel for the pass. The
  kernels built are those that they can pick, instantiated in instances.hpp:

    <0>                    the plain loops, or for short rows the ones block by
                           block (rowsf, rowsb; see bodyf)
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
  /* bodyf and bodyb take the loop block by block for an even ido, if a row has at
     most row_max_bytes and the input of the pass at least block_loop_min_bytes
     (the comment above says why). Each of them has this test in its own `if`:
     Clang compiles the passes to larger code if an inline function returns the
     answer. */
  static constexpr size_t row_max_bytes = 2048;
#if defined(__aarch64__) || defined(_M_ARM64)
  static constexpr size_t block_loop_min_bytes = 64 * 1024;
#else
  static constexpr size_t block_loop_min_bytes = 0;
#endif
  /* the type of the kernels radf4<F> and radb4<F> */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1, const Scalar* wa2,
                      const Scalar* wa3);

  /* the butterfly of radf4 for the pair at x of leg 0; the other legs follow at a distance of s.
     w1 to w3 are the twiddles (re, im) of the pair. y0 and y2 are the pairs of the rows 0 and 2 of
     the block, y1 and y3 the mirrored pairs of the rows 1 and 3. Each output is stored as soon as
     it is computed: by bodyf into ch, by rowsf into a local array o, with y0, y1, y2, y3 = o, o+4,
     o+2, o+6. */
  static ALWAYS_INLINE(void) bflyf(const Vec* RESTRICT x, int s, const Scalar* RESTRICT w1,
                                   const Scalar* RESTRICT w2, const Scalar* RESTRICT w3,
                                   Vec* RESTRICT y0, Vec* RESTRICT y1, Vec* RESTRICT y2,
                                   Vec* RESTRICT y3)
  {
    Reg cr1 = x[s], ci1 = x[s + 1];
    Reg wr = LD_PS1(w1[0]), wi = LD_PS1(w1[1]);
    VCPLXMULCONJ(cr1, ci1, wr, wi);
    Reg cr2 = x[2 * s], ci2 = x[2 * s + 1];
    wr = LD_PS1(w2[0]);
    wi = LD_PS1(w2[1]);
    VCPLXMULCONJ(cr2, ci2, wr, wi);
    Reg cr3 = x[3 * s], ci3 = x[3 * s + 1];
    wr = LD_PS1(w3[0]);
    wi = LD_PS1(w3[1]);
    VCPLXMULCONJ(cr3, ci3, wr, wi);
    const Reg tr1 = VADD(cr1, cr3);
    const Reg tr4 = VSUB(cr3, cr1);
    const Reg tr2 = VADD(x[0], cr2);
    const Reg tr3 = VSUB(x[0], cr2);
    y0[0]         = VADD(tr1, tr2);
    y3[0]         = VSUB(tr2, tr1);
    const Reg ti1 = VADD(ci1, ci3);
    const Reg ti4 = VSUB(ci1, ci3);
    y2[0]         = VADD(ti4, tr3);
    y1[0]         = VSUB(tr3, ti4);
    const Reg ti2 = VADD(x[1], ci2);
    const Reg ti3 = VSUB(x[1], ci2);
    y0[1]         = VADD(ti1, ti2);
    y3[1]         = VSUB(ti1, ti2);
    y2[1]         = VADD(tr4, ti3);
    y1[1]         = VSUB(tr4, ti3);
  }

  /* radf4 for an even ido, block by block. The rows ch0 and ch2 of the block
     fill from the front, ch1 and ch3 (the mirrored pairs) from the back.
     vpl 0: the stores of each butterfly as they come. vpl 4 (16-byte vectors,
     ido % 4 == 0) or 2 (32-byte vectors): each row in whole 64-byte lines,
     one line per row per two pairs (vpl 4) or per pair (vpl 2). A line starts
     with c0 to c3, the vector carried over from the step before (the first
     one for element 0), so that the last line ends with e0 to e3, the last elements.
     The lines are aligned where ch is and ido is a multiple of vpl. */
  static ALWAYS_INLINE(void) rowsf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int pf, const int vpl)
  {
    static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2; /* -sin(pi/4) = -1/sqrt(2) */
    const int           l1ido       = l1 * ido;
    for (int k = 0; k < l1ido; k += ido) {
      const Vec* RESTRICT leg0 = cc + k;
      Vec* RESTRICT       ch0  = ch + 4 * k;
      Vec* RESTRICT       ch1  = ch0 + ido;
      Vec* RESTRICT       ch2  = ch0 + 2 * ido;
      Vec* RESTRICT       ch3  = ch0 + 3 * ido;
      Reg                 o[8], q[8], c0, c1, c2, c3, e0, e1, e2, e3;
      {
        RADF4_FIRST(cc[k], cc[k + l1ido], cc[k + 2 * l1ido], cc[k + 3 * l1ido], c0, c1, c2, c3);
      }
      if (vpl == 4) {
        /* the lines ch0[i-2 .. i+1], ch2[i-2 .. i+1], ch1[ic-2 .. ic+1], ch3[ic-2 .. ic+1]
           from the pairs i and i+2 */
        for (int i = 2; i < ido - 2; i += 4) {
          const int ic = ido - i;
          PF_PREFETCH(pf, ch0 + i - 2, 1);
          PF_PREFETCH(pf, ch2 + i - 2, 1);
          PF_PREFETCH(pf, ch1 + ic - 2, -1);
          PF_PREFETCH(pf, ch3 + ic - 2, -1);
          bflyf(leg0 + i - 1, l1ido, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, o, o + 4, o + 2, o + 6);
          bflyf(leg0 + i + 1, l1ido, wa1 + i, wa2 + i, wa3 + i, q, q + 4, q + 2, q + 6);
          ch0[i - 2]  = c0;
          ch0[i - 1]  = o[0];
          ch0[i]      = o[1];
          ch0[i + 1]  = q[0];
          c0          = q[1];
          ch2[i - 2]  = c2;
          ch2[i - 1]  = o[2];
          ch2[i]      = o[3];
          ch2[i + 1]  = q[2];
          c2          = q[3];
          ch1[ic - 2] = q[5];
          ch1[ic - 1] = o[4];
          ch1[ic]     = o[5];
          ch1[ic + 1] = c1;
          c1          = q[4];
          ch3[ic - 2] = q[7];
          ch3[ic - 1] = o[6];
          ch3[ic]     = o[7];
          ch3[ic + 1] = c3;
          c3          = q[6];
        }
        /* the pair i = ido-2 (ic = 2), with the last elements */
        bflyf(leg0 + ido - 3, l1ido, wa1 + ido - 4, wa2 + ido - 4, wa3 + ido - 4, o, o + 4, o + 2,
              o + 6);
      } else if (vpl == 2) {
        /* the lines ch0[i-2 .. i-1], ch2[i-2 .. i-1], ch1[ic .. ic+1], ch3[ic .. ic+1] */
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          PF_PREFETCH(pf, ch0 + i - 2, 1);
          PF_PREFETCH(pf, ch2 + i - 2, 1);
          PF_PREFETCH(pf, ch1 + ic, -1);
          PF_PREFETCH(pf, ch3 + ic, -1);
          bflyf(leg0 + i - 1, l1ido, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, o, o + 4, o + 2, o + 6);
          ch0[i - 2]  = c0;
          ch0[i - 1]  = o[0];
          c0          = o[1];
          ch2[i - 2]  = c2;
          ch2[i - 1]  = o[2];
          c2          = o[3];
          ch1[ic]     = o[5];
          ch1[ic + 1] = c1;
          c1          = o[4];
          ch3[ic]     = o[7];
          ch3[ic + 1] = c3;
          c3          = o[6];
        }
      } else {
        ch0[0]       = c0;
        ch2[0]       = c2;
        ch1[ido - 1] = c1;
        ch3[ido - 1] = c3;
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          PF_PREFETCH(pf, ch0 + i - 1, 1);
          PF_PREFETCH(pf, ch2 + i - 1, 1);
          PF_PREFETCH(pf, ch1 + ic - 1, -1);
          PF_PREFETCH(pf, ch3 + ic - 1, -1);
          bflyf(leg0 + i - 1, l1ido, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, o, o + 4, o + 2, o + 6);
          ch0[i - 1]  = o[0];
          ch3[ic - 1] = o[6];
          ch2[i - 1]  = o[2];
          ch1[ic - 1] = o[4];
          ch0[i]      = o[1];
          ch3[ic]     = o[7];
          ch2[i]      = o[3];
          ch1[ic]     = o[5];
        }
      }
      {
        RADF4_LAST(cc[ido - 1 + k + l1ido], cc[ido - 1 + k + 3 * l1ido], cc[ido - 1 + k],
                   cc[ido - 1 + k + 2 * l1ido], e0, e1, e2, e3);
      }
      if (vpl == 4) {
        ch0[ido - 4] = c0;
        ch0[ido - 3] = o[0];
        ch0[ido - 2] = o[1];
        ch0[ido - 1] = e0;
        ch2[ido - 4] = c2;
        ch2[ido - 3] = o[2];
        ch2[ido - 2] = o[3];
        ch2[ido - 1] = e2;
        ch1[0]       = e1;
        ch1[1]       = o[4];
        ch1[2]       = o[5];
        ch1[3]       = c1;
        ch3[0]       = e3;
        ch3[1]       = o[6];
        ch3[2]       = o[7];
        ch3[3]       = c3;
      } else if (vpl == 2) {
        ch0[ido - 2] = c0;
        ch0[ido - 1] = e0;
        ch2[ido - 2] = c2;
        ch2[ido - 1] = e2;
        ch1[0]       = e1;
        ch1[1]       = c1;
        ch3[0]       = e3;
        ch3[1]       = c3;
      } else {
        ch0[ido - 1] = e0;
        ch2[ido - 1] = e2;
        ch1[0]       = e1;
        ch3[0]       = e3;
      }
    }
  }

  /* bodyf for an even ido > 2 and an even l1: the blocks k and k+1 at a time,
     the pairs of both in each register (see L::wide), the first and the last
     elements four-lane. For block k+1, the inputs lie ido vectors and the
     outputs 4*ido vectors after those for block k. */
  static ALWAYS_INLINE(void) rows2f(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                    const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                    const Scalar* RESTRICT wa3, const int pf)
  {
    static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2; /* -sin(pi/4) = -1/sqrt(2) */
    const int           l1ido       = l1 * ido;
    for (int k = 0; k < l1ido; k += 2 * ido) {
      const Vec*    leg0  = cc + k;
      Vec* RESTRICT block = ch + 4 * k;
      /* the pairs of the legs 0 and 2; those of the legs 1 and 3 are l1ido after them */
      const Vec *x0 = leg0 + 1, *x2 = x0 + 2 * l1ido;
      /* the pairs of the rows 0 and 2 and the mirrored pairs of the rows 1 and 3 */
      Vec *y0 = block + 1, *y2 = block + 2 * ido + 1;
      Vec *y1 = block + 2 * ido - 3, *y3 = block + 4 * ido - 3;
      for (int r = 0; r < 2; ++r) {
        const Vec* p = leg0 + r * ido;
        Vec*       o = block + 4 * r * ido;
        RADF4_FIRST(p[0], p[l1ido], p[2 * l1ido], p[3 * l1ido], o[0], o[2 * ido - 1], o[2 * ido],
                    o[4 * ido - 1]);
      }
      for (int i = 2; i < ido; i += 2, x0 += 2, x2 += 2, y0 += 2, y2 += 2, y1 -= 2, y3 -= 2) {
        PF_PREFETCH(pf, y0, 1);
        PF_PREFETCH(pf, y0 + 4 * ido, 1);
        PF_PREFETCH(pf, y2, 1);
        PF_PREFETCH(pf, y2 + 4 * ido, 1);
        PF_PREFETCH(pf, y1, -1);
        PF_PREFETCH(pf, y1 + 4 * ido, -1);
        PF_PREFETCH(pf, y3, -1);
        PF_PREFETCH(pf, y3 + 4 * ido, -1);
        /* bflyf */
        WideVec cr1 = YLOAD2(x0 + l1ido, x0 + l1ido + ido);
        WideVec ci1 = YLOAD2(x0 + l1ido + 1, x0 + l1ido + ido + 1);
        WideVec wr = YSET1(wa1 + i - 2), wi = YSET1(wa1 + i - 1);
        YCPLXMULCONJ(cr1, ci1, wr, wi);
        WideVec cr2 = YLOAD2(x2, x2 + ido);
        WideVec ci2 = YLOAD2(x2 + 1, x2 + ido + 1);
        wr          = YSET1(wa2 + i - 2);
        wi          = YSET1(wa2 + i - 1);
        YCPLXMULCONJ(cr2, ci2, wr, wi);
        WideVec cr3 = YLOAD2(x2 + l1ido, x2 + l1ido + ido);
        WideVec ci3 = YLOAD2(x2 + l1ido + 1, x2 + l1ido + ido + 1);
        wr          = YSET1(wa3 + i - 2);
        wi          = YSET1(wa3 + i - 1);
        YCPLXMULCONJ(cr3, ci3, wr, wi);
        const WideVec xr0 = YLOAD2(x0, x0 + ido);
        const WideVec xi0 = YLOAD2(x0 + 1, x0 + ido + 1);
        const WideVec tr1 = YADD(cr1, cr3);
        const WideVec tr4 = YSUB(cr3, cr1);
        const WideVec tr2 = YADD(xr0, cr2);
        const WideVec tr3 = YSUB(xr0, cr2);
        YSTORE2(y0, y0 + 4 * ido, YADD(tr1, tr2));
        YSTORE2(y3, y3 + 4 * ido, YSUB(tr2, tr1));
        const WideVec ti1 = YADD(ci1, ci3);
        const WideVec ti4 = YSUB(ci1, ci3);
        YSTORE2(y2, y2 + 4 * ido, YADD(ti4, tr3));
        YSTORE2(y1, y1 + 4 * ido, YSUB(tr3, ti4));
        const WideVec ti2 = YADD(xi0, ci2);
        const WideVec ti3 = YSUB(xi0, ci2);
        YSTORE2(y0 + 1, y0 + 4 * ido + 1, YADD(ti1, ti2));
        YSTORE2(y3 + 1, y3 + 4 * ido + 1, YSUB(ti1, ti2));
        YSTORE2(y2 + 1, y2 + 4 * ido + 1, YADD(tr4, ti3));
        YSTORE2(y1 + 1, y1 + 4 * ido + 1, YSUB(tr4, ti3));
        Y_KEEP(x0);
        Y_KEEP(x2);
        Y_KEEP(y0);
        Y_KEEP(y2);
        Y_KEEP(y1);
        Y_KEEP(y3);
      }
      for (int r = 0; r < 2; ++r) {
        const Vec* p = leg0 + r * ido;
        Vec*       o = block + 4 * r * ido;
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
        (block_loop_min_bytes == 0 || (size_t) 4 * l1 * ido * sizeof(Vec) >= block_loop_min_bytes))
    {
      rowsf(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
      return;
    }
    Vec* block = ch;
    for (int k = 0; k < l1ido; k += ido, block += 4 * ido) {
      const Vec* leg0 = cc + k;
      RADF4_FIRST(leg0[0], leg0[l1ido], leg0[2 * l1ido], leg0[3 * l1ido], block[0],
                  block[2 * ido - 1], block[2 * ido], block[4 * ido - 1]);
    }
    if (ido < 2) return;
    if (ido == 3) {
      /* one pair per row: i = 2, ic = 1 */
      for (int k = 0; k < l1ido; k += 3) {
        bflyf(cc + k + 1, l1ido, wa1, wa2, wa3, ch + 4 * k + 1, ch + 4 * k + 3, ch + 4 * k + 7,
              ch + 4 * k + 9);
      }
      return;
    }
    if (ido != 2) {
      for (int k = 0; k < l1ido; k += ido) {
        /* the rows 0 to 3 of the block */
        Vec* ch0 = ch + 4 * k;
        Vec* ch1 = ch + 4 * k + ido;
        Vec* ch2 = ch + 4 * k + 2 * ido;
        Vec* ch3 = ch + 4 * k + 3 * ido;
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          PF_PREFETCH(pf, ch0 + i - 1, 1);
          PF_PREFETCH(pf, ch2 + i - 1, 1);
          PF_PREFETCH(pf, ch1 + ic - 1, -1);
          PF_PREFETCH(pf, ch3 + ic - 1, -1);
          bflyf(cc + k + i - 1, l1ido, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, ch0 + i - 1,
                ch1 + ic - 1, ch2 + i - 1, ch3 + ic - 1);
        }
      }
      if (ido % 2 == 1) return;
    }
    block = ch;
    for (int k = 0; k < l1ido; k += ido, block += 4 * ido) {
      const Vec* leg0 = cc + k;
      RADF4_LAST(leg0[ido - 1 + l1ido], leg0[ido - 1 + 3 * l1ido], leg0[ido - 1],
                 leg0[ido - 1 + 2 * l1ido], block[ido - 1], block[ido], block[3 * ido - 1],
                 block[3 * ido]);
    }
  }

  /* the butterfly of radb4 for the pair (i-1, i) of the legs: the pair of leg j goes to d[j*ds],
     d[j*ds + 1], each output as soon as it is computed (into ch, or into a local array o with
     ds = 2). It takes i and the twiddle arrays, because with pointers to the twiddles of the pair,
     as bflyf has them, Clang makes the loop of rowsb longer for 64-bit Arm. */
  static ALWAYS_INLINE(void) bflyb(const Vec* RESTRICT block, int ido, int i,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, Vec* RESTRICT d, int ds)
  {
    /* the pairs of the rows 0 and 2, and the mirrored pairs of the rows 1 and 3, counted back
       from the end of the row: with another order of these sums, Clang reloads more
       addresses in the loops of rowsb. */
    const Vec* x0  = block + i - 1;
    const Vec* x1  = block + 2 * ido - (i + 1);
    const Vec* x2  = block + 2 * ido + i - 1;
    const Vec* x3  = block + 4 * ido - (i + 1);
    const Reg  tr1 = VSUB(x0[0], x3[0]);
    const Reg  tr2 = VADD(x0[0], x3[0]);
    const Reg  ti4 = VSUB(x2[0], x1[0]);
    const Reg  tr3 = VADD(x2[0], x1[0]);
    d[0]           = VADD(tr2, tr3);
    Reg       cr2  = VSUB(tr2, tr3);
    const Reg ti3  = VSUB(x2[1], x1[1]);
    const Reg tr4  = VADD(x2[1], x1[1]);
    Reg       cr1  = VSUB(tr1, tr4);
    Reg       cr3  = VADD(tr1, tr4);
    const Reg ti1  = VADD(x0[1], x3[1]);
    const Reg ti2  = VSUB(x0[1], x3[1]);
    d[1]           = VADD(ti2, ti3);
    Reg ci2        = VSUB(ti2, ti3);
    Reg ci1        = VADD(ti1, ti4);
    Reg ci3        = VSUB(ti1, ti4);
    VCPLXMUL(cr1, ci1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
    d[ds]     = cr1;
    d[ds + 1] = ci1;
    VCPLXMUL(cr2, ci2, LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]));
    d[2 * ds]     = cr2;
    d[2 * ds + 1] = ci2;
    VCPLXMUL(cr3, ci3, LD_PS1(wa3[i - 2]), LD_PS1(wa3[i - 1]));
    d[3 * ds]     = cr3;
    d[3 * ds + 1] = ci3;
  }

  /* radb4 for an even ido, block by block. ch0 to ch3 are row k of the legs;
     all four fill from the front. vpl, c0 to c3 and e0 to e3 as in rowsf. */
  static ALWAYS_INLINE(void) rowsb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int pf, const int vpl)
  {
    static const Scalar minus_sqrt2 = (Scalar) -M_SQRT2; /* -2*sin(pi/4) = -sqrt(2) */
    static const Scalar two         = 2;
    const int           l1ido       = l1 * ido;
    for (int k = 0; k < l1ido; k += ido) {
      const Vec* RESTRICT block = cc + 4 * k;
      Vec* RESTRICT       ch0   = ch + k;
      Vec* RESTRICT       ch1   = ch0 + l1ido;
      Vec* RESTRICT       ch2   = ch0 + 2 * l1ido;
      Vec* RESTRICT       ch3   = ch0 + 3 * l1ido;
      Reg                 o[8], q[8], c0, c1, c2, c3, e0, e1, e2, e3;
      {
        Reg tr1, tr2, tr3, tr4;
        RADB4_FIRST(block[0], block[4 * ido - 1], block[2 * ido], block[2 * ido - 1], c0, c1, c2,
                    c3);
      }
      if (vpl == 4) {
        for (int i = 2; i < ido - 2; i += 4) {
          PF_PREFETCH(pf, ch0 + i - 2, 1);
          PF_PREFETCH(pf, ch1 + i - 2, 1);
          PF_PREFETCH(pf, ch2 + i - 2, 1);
          PF_PREFETCH(pf, ch3 + i - 2, 1);
          bflyb(block, ido, i, wa1, wa2, wa3, o, 2);
          bflyb(block, ido, i + 2, wa1, wa2, wa3, q, 2);
          ch0[i - 2] = c0;
          ch0[i - 1] = o[0];
          ch0[i]     = o[1];
          ch0[i + 1] = q[0];
          c0         = q[1];
          ch1[i - 2] = c1;
          ch1[i - 1] = o[2];
          ch1[i]     = o[3];
          ch1[i + 1] = q[2];
          c1         = q[3];
          ch2[i - 2] = c2;
          ch2[i - 1] = o[4];
          ch2[i]     = o[5];
          ch2[i + 1] = q[4];
          c2         = q[5];
          ch3[i - 2] = c3;
          ch3[i - 1] = o[6];
          ch3[i]     = o[7];
          ch3[i + 1] = q[6];
          c3         = q[7];
        }
        bflyb(block, ido, ido - 2, wa1, wa2, wa3, o, 2);
      } else if (vpl == 2) {
        for (int i = 2; i < ido; i += 2) {
          PF_PREFETCH(pf, ch0 + i - 2, 1);
          PF_PREFETCH(pf, ch1 + i - 2, 1);
          PF_PREFETCH(pf, ch2 + i - 2, 1);
          PF_PREFETCH(pf, ch3 + i - 2, 1);
          bflyb(block, ido, i, wa1, wa2, wa3, o, 2);
          ch0[i - 2] = c0;
          ch0[i - 1] = o[0];
          c0         = o[1];
          ch1[i - 2] = c1;
          ch1[i - 1] = o[2];
          c1         = o[3];
          ch2[i - 2] = c2;
          ch2[i - 1] = o[4];
          c2         = o[5];
          ch3[i - 2] = c3;
          ch3[i - 1] = o[6];
          c3         = o[7];
        }
      } else {
        ch0[0] = c0;
        ch1[0] = c1;
        ch2[0] = c2;
        ch3[0] = c3;
        for (int i = 2; i < ido; i += 2) {
          PF_PREFETCH(pf, ch0 + i - 1, 1);
          PF_PREFETCH(pf, ch1 + i - 1, 1);
          PF_PREFETCH(pf, ch2 + i - 1, 1);
          PF_PREFETCH(pf, ch3 + i - 1, 1);
          bflyb(block, ido, i, wa1, wa2, wa3, o, 2);
          ch0[i - 1] = o[0];
          ch0[i]     = o[1];
          ch1[i - 1] = o[2];
          ch1[i]     = o[3];
          ch2[i - 1] = o[4];
          ch2[i]     = o[5];
          ch3[i - 1] = o[6];
          ch3[i]     = o[7];
        }
      }
      {
        RADB4_LAST(block[ido], block[3 * ido], block[ido - 1], block[3 * ido - 1], e0, e1, e2, e3);
      }
      if (vpl == 4) {
        ch0[ido - 4] = c0;
        ch0[ido - 3] = o[0];
        ch0[ido - 2] = o[1];
        ch0[ido - 1] = e0;
        ch1[ido - 4] = c1;
        ch1[ido - 3] = o[2];
        ch1[ido - 2] = o[3];
        ch1[ido - 1] = e1;
        ch2[ido - 4] = c2;
        ch2[ido - 3] = o[4];
        ch2[ido - 2] = o[5];
        ch2[ido - 1] = e2;
        ch3[ido - 4] = c3;
        ch3[ido - 3] = o[6];
        ch3[ido - 2] = o[7];
        ch3[ido - 1] = e3;
      } else if (vpl == 2) {
        ch0[ido - 2] = c0;
        ch0[ido - 1] = e0;
        ch1[ido - 2] = c1;
        ch1[ido - 1] = e1;
        ch2[ido - 2] = c2;
        ch2[ido - 1] = e2;
        ch3[ido - 2] = c3;
        ch3[ido - 1] = e3;
      } else {
        ch0[ido - 1] = e0;
        ch1[ido - 1] = e1;
        ch2[ido - 1] = e2;
        ch3[ido - 1] = e3;
      }
    }
  }

  /* bodyb for an even ido > 2 and an even l1: the blocks k and k+1 at a time,
     the pairs of both in each register (see L::wide), the first and the last
     elements four-lane. For block k+1, the inputs lie 4*ido vectors and the
     outputs ido vectors after those for block k. */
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
      const Vec* block = cc + 4 * k;
      Vec*       leg0  = ch + k;
      /* the pairs of the rows 0 and 2 and the mirrored pairs of the rows 1 and 3 */
      const Vec *x0 = block + 1, *x2 = block + 2 * ido + 1;
      const Vec *x3 = block + 4 * ido - 3, *x1 = block + 2 * ido - 3;
      /* the pairs of the legs */
      Vec *y0 = leg0 + 1, *y1 = y0 + l1ido, *y2 = y0 + 2 * l1ido, *y3 = y0 + 3 * l1ido;
      for (int r = 0; r < 2; ++r) {
        const Vec* p = block + 4 * r * ido;
        Vec*       o = leg0 + r * ido;
        Reg        tr1, tr2, tr3, tr4;
        RADB4_FIRST(p[0], p[4 * ido - 1], p[2 * ido], p[2 * ido - 1], o[0], o[l1ido], o[2 * l1ido],
                    o[3 * l1ido]);
      }
      for (int i  = 2; i < ido;
           i += 2, x0 += 2, x2 += 2, x3 -= 2, x1 -= 2, y0 += 2, y1 += 2, y2 += 2, y3 += 2)
      {
        PF_PREFETCH(pf, y0, 1);
        PF_PREFETCH(pf, y0 + ido, 1);
        PF_PREFETCH(pf, y1, 1);
        PF_PREFETCH(pf, y1 + ido, 1);
        PF_PREFETCH(pf, y2, 1);
        PF_PREFETCH(pf, y2 + ido, 1);
        PF_PREFETCH(pf, y3, 1);
        PF_PREFETCH(pf, y3 + ido, 1);
        const WideVec x0r = YLOAD2(x0, x0 + 4 * ido), x0i = YLOAD2(x0 + 1, x0 + 4 * ido + 1);
        const WideVec x2r = YLOAD2(x2, x2 + 4 * ido), x2i = YLOAD2(x2 + 1, x2 + 4 * ido + 1);
        const WideVec x3r = YLOAD2(x3, x3 + 4 * ido), x3i = YLOAD2(x3 + 1, x3 + 4 * ido + 1);
        const WideVec x1r = YLOAD2(x1, x1 + 4 * ido), x1i = YLOAD2(x1 + 1, x1 + 4 * ido + 1);
        /* bflyb */
        const WideVec tr1 = YSUB(x0r, x3r);
        const WideVec tr2 = YADD(x0r, x3r);
        const WideVec ti4 = YSUB(x2r, x1r);
        const WideVec tr3 = YADD(x2r, x1r);
        YSTORE2(y0, y0 + ido, YADD(tr2, tr3));
        WideVec       cr2 = YSUB(tr2, tr3);
        const WideVec ti3 = YSUB(x2i, x1i);
        const WideVec tr4 = YADD(x2i, x1i);
        WideVec       cr1 = YSUB(tr1, tr4);
        WideVec       cr3 = YADD(tr1, tr4);
        const WideVec ti1 = YADD(x0i, x3i);
        const WideVec ti2 = YSUB(x0i, x3i);
        YSTORE2(y0 + 1, y0 + ido + 1, YADD(ti2, ti3));
        WideVec ci2 = YSUB(ti2, ti3);
        WideVec ci1 = YADD(ti1, ti4);
        WideVec ci3 = YSUB(ti1, ti4);
        WideVec wr = YSET1(wa1 + i - 2), wi = YSET1(wa1 + i - 1);
        YCPLXMUL_FSIGN(cr1, ci1, wr, wi);
        YSTORE2(y1, y1 + ido, cr1);
        YSTORE2(y1 + 1, y1 + ido + 1, ci1);
        wr = YSET1(wa2 + i - 2);
        wi = YSET1(wa2 + i - 1);
        YCPLXMUL_FSIGN(cr2, ci2, wr, wi);
        YSTORE2(y2, y2 + ido, cr2);
        YSTORE2(y2 + 1, y2 + ido + 1, ci2);
        wr = YSET1(wa3 + i - 2);
        wi = YSET1(wa3 + i - 1);
        YCPLXMUL_FSIGN(cr3, ci3, wr, wi);
        YSTORE2(y3, y3 + ido, cr3);
        YSTORE2(y3 + 1, y3 + ido + 1, ci3);
        Y_KEEP(x0);
        Y_KEEP(x2);
        Y_KEEP(x3);
        Y_KEEP(x1);
        Y_KEEP(y0);
        Y_KEEP(y1);
        Y_KEEP(y2);
        Y_KEEP(y3);
      }
      for (int r = 0; r < 2; ++r) {
        const Vec* p = block + 4 * r * ido;
        Vec*       o = leg0 + r * ido;
        RADB4_LAST(p[ido], p[3 * ido], p[ido - 1], p[3 * ido - 1], o[ido - 1], o[ido - 1 + l1ido],
                   o[ido - 1 + 2 * l1ido], o[ido - 1 + 3 * l1ido]);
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
        (block_loop_min_bytes == 0 || (size_t) 4 * l1 * ido * sizeof(Vec) >= block_loop_min_bytes))
    {
      rowsb(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
      return;
    }
    const Vec* block = cc;
    for (int k = 0; k < l1ido; k += ido, block += 4 * ido) {
      Vec* leg0 = ch + k;
      Reg  tr1, tr2, tr3, tr4;
      RADB4_FIRST(block[0], block[4 * ido - 1], block[2 * ido], block[2 * ido - 1], leg0[0],
                  leg0[l1ido], leg0[2 * l1ido], leg0[3 * l1ido]);
    }
    if (ido < 2) return;
    if (ido == 3) {
      /* one pair per row: i = 2, ic = 1 */
      for (int k = 0; k < l1ido; k += 3) {
        bflyb(cc + 4 * k, 3, 2, wa1, wa2, wa3, ch + k + 1, l1ido);
      }
      return;
    }
    if (ido != 2) {
      for (int k = 0; k < l1ido; k += ido) {
        Vec* RESTRICT y0 = ch + k + 1; /* the pair of leg 0 */
        for (int i = 2; i < ido; i += 2, y0 += 2) {
          PF_PREFETCH(pf, y0, 1);
          PF_PREFETCH(pf, y0 + l1ido, 1);
          PF_PREFETCH(pf, y0 + 2 * l1ido, 1);
          PF_PREFETCH(pf, y0 + 3 * l1ido, 1);
          bflyb(cc + 4 * k, ido, i, wa1, wa2, wa3, y0, l1ido);
        }
      }
      if (ido % 2 == 1) return;
    }
    block = cc;
    for (int k = 0; k < l1ido; k += ido, block += 4 * ido) {
      Vec* leg0 = ch + k;
      RADB4_LAST(block[ido], block[3 * ido], block[ido - 1], block[3 * ido - 1], leg0[ido - 1],
                 leg0[ido - 1 + l1ido], leg0[ido - 1 + 2 * l1ido], leg0[ido - 1 + 3 * l1ido]);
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
     PF_LINES and the pass has two blocks to pair (ido even and > 2, l1 even),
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
