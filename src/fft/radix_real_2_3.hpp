/* The real passes of radix 2 and 3: Real2 and Real3. instances.hpp instantiates their kernels.

   Contract: A pass reads l1*ip*ido vectors from cc and writes as many to ch, for the radix ip.
   The two arrays do not overlap. In the real passes ido counts real vectors, and can be odd or
   even.

   Needs: the layout (pffft_layout.hpp), PF_ALL and PF_PREFETCH (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

namespace {
/*
  The real radix-2 passes, forward and backward, a template of the layout
  L, as Cplx3: bodyf and bodyb are their loops, which take the flags pf of
  the pass (PF_ALL: the prefetches); radf2<F> and radb2<F>, out of line, are
  the kernels that a pass calls, which inline them with the flags F as a
  constant; callf() and callb() pick the kernel for the flags pf of the
  pass.
*/
template <class L> struct Real2
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the type of the kernels radf2<F> and radb2<F> */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1);

  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const int pf)
  {
    static const Scalar minus_one = -1;
    const int           l1ido     = l1 * ido;
    Vec*                block     = ch;
    for (int k = 0; k < l1ido; k += ido, block += 2 * ido) {
      const Vec* leg0 = cc + k;
      const Reg  x0 = leg0[0], x1 = leg0[l1ido];
      block[0]           = VADD(x0, x1);
      block[2 * ido - 1] = VSUB(x0, x1);
    }
    if (ido < 2) return;
    if (ido != 2) {
      for (int k = 0; k < l1ido; k += ido) {
        /* row k of the legs 0 and 1 */
        const Vec* cc0 = cc + k;
        const Vec* cc1 = cc + k + l1ido;
        /* the rows 0 and 1 of the block */
        Vec* ch0 = ch + 2 * k;
        Vec* ch1 = ch + 2 * k + ido;
        for (int i = 2; i < ido; i += 2) {
          const int  ic = ido - i;
          const Vec* x0 = cc0 + i - 1;
          const Vec* x1 = cc1 + i - 1;
          Vec*       y0 = ch0 + i - 1;
          Vec*       y1 = ch1 + ic - 1;
          PF_PREFETCH(pf, ch0 + i - 1, 1);
          PF_PREFETCH(pf, ch1 + ic - 1, -1);
          Reg       dr1 = x1[0], di1 = x1[1];
          const Reg br = x0[0], bi = x0[1];
          VCPLXMULCONJ(dr1, di1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
          y0[1] = VADD(bi, di1);
          y1[1] = VSUB(di1, bi);
          y0[0] = VADD(br, dr1);
          y1[0] = VSUB(br, dr1);
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < l1ido; k += ido) {
      ch[2 * k + ido]     = SVMUL(minus_one, cc[k + l1ido + ido - 1]);
      ch[2 * k + ido - 1] = cc[k + ido - 1];
    }
  }

  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const int pf)
  {
    static const Scalar minus_two = -2;
    const int           l1ido     = l1 * ido;
    const Vec*          block     = cc;
    for (int k = 0; k < l1ido; k += ido, block += 2 * ido) {
      Vec*      leg0 = ch + k;
      const Reg x0 = block[0], x1 = block[2 * ido - 1];
      leg0[0]     = VADD(x0, x1);
      leg0[l1ido] = VSUB(x0, x1);
    }
    if (ido < 2) return;
    if (ido != 2) {
      for (int k = 0; k < l1ido; k += ido) {
        /* the rows 0 and 1 of the block */
        const Vec* cc0 = cc + 2 * k;
        const Vec* cc1 = cc + 2 * k + ido;
        /* row k of the legs 0 and 1 */
        Vec* ch0 = ch + k;
        Vec* ch1 = ch + k + l1ido;
        for (int i = 2; i < ido; i += 2) {
          const int  ic = ido - i;
          const Vec* x0 = cc0 + i - 1;
          const Vec* x1 = cc1 + ic - 1;
          Vec*       y0 = ch0 + i - 1;
          Vec*       y1 = ch1 + i - 1;
          PF_PREFETCH(pf, ch0 + i - 1, 1);
          PF_PREFETCH(pf, ch1 + i - 1, 1);
          const Reg a = x0[0], b = x1[0];
          const Reg c = x0[1], d = x1[1];
          y0[0]   = VADD(a, b);
          Reg dr1 = VSUB(a, b);
          y0[1]   = VSUB(c, d);
          Reg di1 = VADD(c, d);
          VCPLXMUL(dr1, di1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
          y1[0] = dr1;
          y1[1] = di1;
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < l1ido; k += ido) {
      const Reg x0 = cc[2 * k + ido - 1], x1 = cc[2 * k + ido];
      ch[k + ido - 1]         = VADD(x0, x0);
      ch[k + l1ido + ido - 1] = SVMUL(minus_two, x1);
    }
  }

  template <int F>
  static NEVER_INLINE(void) radf2(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1)
  {
    bodyf(ido, l1, cc, ch, wa1, F);
  }
  template <int F>
  static NEVER_INLINE(void) radb2(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1)
  {
    bodyb(ido, l1, cc, ch, wa1, F);
  }

  /* the forward (backward) kernel <PF_ALL> if pf has PF_ALL and the layout
     prefetches, else <0> */
  static ALWAYS_INLINE(void) callf([[maybe_unused]] int pf, int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, const Scalar* wa1)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) radf2<PF_ALL>(ido, l1, cc, ch, wa1);
      else radf2<0>(ido, l1, cc, ch, wa1);
    } else {
      radf2<0>(ido, l1, cc, ch, wa1);
    }
  }
  static ALWAYS_INLINE(void) callb([[maybe_unused]] int pf, int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, const Scalar* wa1)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) radb2<PF_ALL>(ido, l1, cc, ch, wa1);
      else radb2<0>(ido, l1, cc, ch, wa1);
    } else {
      radb2<0>(ido, l1, cc, ch, wa1);
    }
  }
};
} /* namespace */

/* the real radix-3 forward butterfly of Real3::rowsf and of the ido == 3
   path of Real3::bodyf for one pair (i-1, i), after its twiddle
   multiplications: from the leg-0 pair (c0r, c0i) and the caller's
   twiddled pairs (dr2, di2), (dr3, di3) of legs 1 and 2, the outputs
   (d0r, d0i) and (d2r, d2i) of rows 0 and 2 (at i-1, i) and (d1r, d1i) of
   row 1 (at ic-1, ic) */
#define RADF3_BFLY(c0r, c0i, d0r, d0i, d1r, d1i, d2r, d2i) \
  cr2 = VADD(dr2, dr3);                                    \
  ci2 = VADD(di2, di3);                                    \
  d0r = VADD(c0r, cr2);                                    \
  d0i = VADD(c0i, ci2);                                    \
  tr2 = SVMADD(taur, cr2, c0r);                            \
  ti2 = SVMADD(taur, ci2, c0i);                            \
  tr3 = SVMUL(taui, VSUB(di2, di3));                       \
  ti3 = SVMUL(taui, VSUB(dr3, dr2));                       \
  d2r = VADD(tr2, tr3);                                    \
  d1r = VSUB(tr2, tr3);                                    \
  d2i = VADD(ti2, ti3);                                    \
  d1i = VSUB(ti3, ti2)

/* the real radix-3 backward butterfly of Real3::rowsb and of the ido == 3
   path of Real3::bodyb for one pair (i-1, i): inputs (a0r, a0i) of row
   3k, (a1r, a1i) of row 3k+1 (the mirrored pair ic-1, ic) and (a2r, a2i)
   of row 3k+2, the twiddles (w1r, w1i), (w2r, w2i) as vectors the caller
   loaded; output j goes to (djr, dji) */
#define RADB3_BFLY(a0r, a0i, a1r, a1i, a2r, a2i, w1r, w1i, w2r, w2i, d0r, d0i, d1r, d1i, d2r, d2i) \
  tr2 = VADD(a2r, a1r);                                                                            \
  cr2 = SVMADD(taur, tr2, a0r);                                                                    \
  d0r = VADD(a0r, tr2);                                                                            \
  ti2 = VSUB(a2i, a1i);                                                                            \
  ci2 = SVMADD(taur, ti2, a0i);                                                                    \
  d0i = VADD(a0i, ti2);                                                                            \
  cr3 = SVMUL(taui, VSUB(a2r, a1r));                                                               \
  ci3 = SVMUL(taui, VADD(a2i, a1i));                                                               \
  dr2 = VSUB(cr2, ci3);                                                                            \
  dr3 = VADD(cr2, ci3);                                                                            \
  di2 = VADD(ci2, cr3);                                                                            \
  di3 = VSUB(ci2, cr3);                                                                            \
  VCPLXMUL(dr2, di2, w1r, w1i);                                                                    \
  d1r = dr2;                                                                                       \
  d1i = di2;                                                                                       \
  VCPLXMUL(dr3, di3, w2r, w2i);                                                                    \
  d2r = dr3;                                                                                       \
  d2i = di3

namespace {
/*
  The real radix-3 passes, forward and backward, a template of the layout
  L, as Real2: bodyf and bodyb, the kernels radf3<F> and radb3<F> that a
  pass calls, and callf() and callb(), which pick them. rowsf and rowsb
  are the i-loops of bodyf and bodyb over all k; with even (ido even),
  each k ends with its Nyquist terms, while its blocks are still in cache.
  even is a constant, as pf is, so the odd-ido loop compiles as if the
  tail were not there.

  The odd-radix passes, Real3 and Real5, take an even ido too, so that
  factorize_real can put a radix-8 or radix-6 pass last, after the 3s and 5s.
  The i-loop handles the complex pairs (i-1, i) of each leg; with ido
  even, that leaves the last element, ido-1: the leg's Nyquist term, a
  real x_j at frequency ido/2. Its twiddle is exp(-i*pi*j/p), the table's
  exp(-2*i*pi*j*f/(p*ido)) at f = ido/2, so it needs no table entry. For
  a radix p pass, the p of them make the output frequencies (2m+1)*ido/2:
    X_m = sum_j x_j exp(-i*pi*j*(2m+1)/p),  m = 0 .. (p-1)/2,
  the rest being their conjugates. Re X_m goes to ch(ido-1, 2m) and
  Im X_m to ch(0, 2m+1), the half-complex places of frequency
  (2m+1)*ido/2 in the output block of p*ido, and the real
  X_(p-1)/2 = x0 - x1 + x2 - ... is the block's Nyquist term, at
  ch(ido-1, p-1). Backward, unnormalized like the rest,
    x_j = 2 Re sum_{m < (p-1)/2} X_m exp(i*pi*j*(2m+1)/p) + (-1)^j X_(p-1)/2.
  radf4/radb4 do the same in their ido % 2 == 0 tails.
*/
template <class L> struct Real3
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the type of the kernels radf3<F> and radb3<F> */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1,
                      const Scalar* wa2);

  static ALWAYS_INLINE(void) rowsf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const int pf,
                                   const int even)
  {
    static const Scalar taur       = (Scalar) -0.5;                   /* cos(2*pi/3)   */
    static const Scalar taui       = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    static const Scalar minus_taui = (Scalar) -0.86602540378443864676;
    /* the temporaries of RADF3_BFLY */
    Reg ci2, cr2, ti2, ti3, tr2, tr3;
    for (int k = 0; k < l1; k++) {
      /* the legs 0, 1 and 2 of the input */
      const Vec* cc0 = cc + k * ido;
      const Vec* cc1 = cc + (k + l1) * ido;
      const Vec* cc2 = cc + (k + 2 * l1) * ido;
      /* the rows 0, 1 and 2 of the output */
      Vec* ch0 = ch + 3 * k * ido;
      Vec* ch1 = ch + (3 * k + 1) * ido;
      Vec* ch2 = ch + (3 * k + 2) * ido;
      for (int i = 2; i < ido; i += 2) {
        const int ic = ido - i;
        PF_PREFETCH(pf, ch0 + i - 1, 1);
        PF_PREFETCH(pf, ch2 + i - 1, 1);
        PF_PREFETCH(pf, ch1 + ic - 1, -1);
        const Reg wr1 = LD_PS1(wa1[i - 2]), wi1 = LD_PS1(wa1[i - 1]);
        Reg       dr2 = cc1[i - 1], di2 = cc1[i];
        VCPLXMULCONJ(dr2, di2, wr1, wi1);

        const Reg wr2 = LD_PS1(wa2[i - 2]), wi2 = LD_PS1(wa2[i - 1]);
        Reg       dr3 = cc2[i - 1], di3 = cc2[i];
        VCPLXMULCONJ(dr3, di3, wr2, wi2);

        RADF3_BFLY(cc0[i - 1], cc0[i], ch0[i - 1], ch0[i], ch1[ic - 1], ch1[ic], ch2[i - 1],
                   ch2[i]);
      }
      if (even) {
        /* the Nyquist terms x_j (see above): with W = exp(-i*pi/3),
           X0 = x0 + x1 W + x2 W^2 = x0 + (x1 - x2)/2 - i sin(pi/3) (x1 + x2)
           and X1 = x0 - x1 + x2 */
        const Reg x0 = cc0[ido - 1];
        const Reg x1 = cc1[ido - 1];
        const Reg x2 = cc2[ido - 1];
        const Reg d  = VSUB(x2, x1);
        ch0[ido - 1] = SVMADD(taur, d, x0);             /* Re X0 */
        ch1[0]       = SVMUL(minus_taui, VADD(x1, x2)); /* Im X0 */
        ch2[ido - 1] = VADD(x0, d);                     /* X1 */
      }
    }
  }

  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const int pf)
  {
    static const Scalar taur = (Scalar) -0.5;                   /* cos(2*pi/3)   */
    static const Scalar taui = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    for (int k = 0; k < l1; k++) {
      const Reg x0 = cc[k * ido], x1 = cc[(k + l1) * ido], x2 = cc[(k + 2 * l1) * ido];
      Vec*      ch0 = ch + 3 * k * ido;
      Vec*      ch1 = ch + (3 * k + 1) * ido;
      Vec*      ch2 = ch + (3 * k + 2) * ido;
      const Reg cr2 = VADD(x1, x2);
      ch0[0]        = VADD(x0, cr2);
      ch2[0]        = SVMUL(taui, VSUB(x2, x1));
      ch1[ido - 1]  = SVMADD(taur, cr2, x0);
    }
    if (ido == 1) return;
    if (ido == 3) {
      /* Fast path: inner loop executes exactly once with i=2, ic=1 */
      const Reg wr1 = LD_PS1(wa1[0]), wi1 = LD_PS1(wa1[1]);
      const Reg wr2 = LD_PS1(wa2[0]), wi2 = LD_PS1(wa2[1]);
      /* the temporaries of RADF3_BFLY */
      Reg ci2, cr2, ti2, ti3, tr2, tr3;
      for (int k = 0; k < l1; k++) {
        Reg dr2 = cc[1 + (k + l1) * ido], di2 = cc[2 + (k + l1) * ido];
        VCPLXMULCONJ(dr2, di2, wr1, wi1);
        Reg dr3 = cc[1 + (k + l1 * 2) * ido], di3 = cc[2 + (k + l1 * 2) * ido];
        VCPLXMULCONJ(dr3, di3, wr2, wi2);
        RADF3_BFLY(cc[1 + k * ido], cc[2 + k * ido], ch[1 + 3 * k * ido], ch[2 + 3 * k * ido],
                   ch[0 + (3 * k + 1) * ido], ch[1 + (3 * k + 1) * ido], ch[1 + (3 * k + 2) * ido],
                   ch[2 + (3 * k + 2) * ido]);
      }
      return;
    }
    if (ido & 1) {
      rowsf(ido, l1, cc, ch, wa1, wa2, pf, 0);
    } else {
      rowsf(ido, l1, cc, ch, wa1, wa2, pf, 1);
    }
  }

  static ALWAYS_INLINE(void) rowsb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const int pf,
                                   const int even)
  {
    static const Scalar taur = (Scalar) -0.5;                   /* cos(2*pi/3)   */
    static const Scalar taui = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    static const Scalar minus_taui_2 = (Scalar) -1.7320508075688772935;
    /* the temporaries of RADB3_BFLY */
    Reg ci2, ci3, di2, di3, cr2, cr3, dr2, dr3, ti2, tr2;
    for (int k = 0; k < l1; k++) {
      /* the rows 0, 1 and 2 of the input */
      const Vec* cc0 = cc + 3 * k * ido;
      const Vec* cc1 = cc + (3 * k + 1) * ido;
      const Vec* cc2 = cc + (3 * k + 2) * ido;
      /* the legs 0, 1 and 2 of the output */
      Vec* ch0 = ch + k * ido;
      Vec* ch1 = ch + (k + l1) * ido;
      Vec* ch2 = ch + (k + 2 * l1) * ido;
      for (int i = 2; i < ido; i += 2) {
        const int ic = ido - i;
        PF_PREFETCH(pf, ch0 + i - 1, 1);
        PF_PREFETCH(pf, ch1 + i - 1, 1);
        PF_PREFETCH(pf, ch2 + i - 1, 1);
        RADB3_BFLY(cc0[i - 1], cc0[i], cc1[ic - 1], cc1[ic], cc2[i - 1], cc2[i], LD_PS1(wa1[i - 2]),
                   LD_PS1(wa1[i - 1]), LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]), ch0[i - 1], ch0[i],
                   ch1[i - 1], ch1[i], ch2[i - 1], ch2[i]);
      }
      if (even) {
        /* the Nyquist terms, from Re X0, Im X0 and X1 (see above):
           x0 = 2 Re X0 + X1, x1, x2 = +-(Re X0 - X1) - sqrt(3) Im X0 */
        const Reg r  = cc0[ido - 1];
        const Reg im = cc1[0];
        const Reg q  = cc2[ido - 1];
        const Reg d  = VSUB(r, q);
        const Reg w  = SVMUL(minus_taui_2, im);
        ch0[ido - 1] = VADD(VADD(r, r), q);
        ch1[ido - 1] = VADD(d, w);
        ch2[ido - 1] = VSUB(w, d);
      }
    }
  }

  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const int pf)
  {
    static const Scalar taur   = (Scalar) -0.5;                   /* cos(2*pi/3)   */
    static const Scalar taui   = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    static const Scalar taui_2 = (Scalar) 1.7320508075688772935;  /* 2*sin(2*pi/3) = sqrt(3) */
    for (int k = 0; k < l1; k++) {
      const Vec* cc0         = cc + 3 * k * ido;
      const Vec* cc1         = cc + (3 * k + 1) * ido;
      const Vec* cc2         = cc + (3 * k + 2) * ido;
      const Reg  x0          = cc0[0];
      const Reg  tr2         = VADD(cc1[ido - 1], cc1[ido - 1]);
      const Reg  cr2         = SVMADD(taur, tr2, x0);
      const Reg  ci3         = SVMUL(taui_2, cc2[0]);
      ch[k * ido]            = VADD(x0, tr2);
      ch[(k + l1) * ido]     = VSUB(cr2, ci3);
      ch[(k + 2 * l1) * ido] = VADD(cr2, ci3);
    }
    if (ido == 1) return;
    if (ido == 3) {
      /* Fast path: inner loop executes exactly once with i=2, ic=1 */
      const Reg wa1_r = LD_PS1(wa1[0]), wa1_i = LD_PS1(wa1[1]);
      const Reg wa2_r = LD_PS1(wa2[0]), wa2_i = LD_PS1(wa2[1]);
      /* the temporaries of RADB3_BFLY */
      Reg ci2, ci3, di2, di3, cr2, cr3, dr2, dr3, ti2, tr2;
      for (int k = 0; k < l1; k++) {
        RADB3_BFLY(cc[1 + 3 * k * ido], cc[2 + 3 * k * ido], cc[0 + (3 * k + 1) * ido],
                   cc[1 + (3 * k + 1) * ido], cc[1 + (3 * k + 2) * ido], cc[2 + (3 * k + 2) * ido],
                   wa1_r, wa1_i, wa2_r, wa2_i, ch[1 + k * ido], ch[2 + k * ido],
                   ch[1 + (k + l1) * ido], ch[2 + (k + l1) * ido], ch[1 + (k + 2 * l1) * ido],
                   ch[2 + (k + 2 * l1) * ido]);
      }
      return;
    }
    if (ido & 1) {
      rowsb(ido, l1, cc, ch, wa1, wa2, pf, 0);
    } else {
      rowsb(ido, l1, cc, ch, wa1, wa2, pf, 1);
    }
  }

  template <int F>
  static NEVER_INLINE(void) radf3(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2)
  {
    bodyf(ido, l1, cc, ch, wa1, wa2, F);
  }
  template <int F>
  static NEVER_INLINE(void) radb3(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2)
  {
    bodyb(ido, l1, cc, ch, wa1, wa2, F);
  }

  /* the forward (backward) kernel <PF_ALL> if pf has PF_ALL and the layout
     prefetches, else <0> */
  static ALWAYS_INLINE(void) callf([[maybe_unused]] int pf, int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) radf3<PF_ALL>(ido, l1, cc, ch, wa1, wa2);
      else radf3<0>(ido, l1, cc, ch, wa1, wa2);
    } else {
      radf3<0>(ido, l1, cc, ch, wa1, wa2);
    }
  }
  static ALWAYS_INLINE(void) callb([[maybe_unused]] int pf, int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) radb3<PF_ALL>(ido, l1, cc, ch, wa1, wa2);
      else radb3<0>(ido, l1, cc, ch, wa1, wa2);
    } else {
      radb3<0>(ido, l1, cc, ch, wa1, wa2);
    }
  }
};
} /* namespace */
#undef RADF3_BFLY
#undef RADB3_BFLY
