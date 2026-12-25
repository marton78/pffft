/* The real passes of radix 5, 8 and 6: Real5, Real8 and Real6. instances.hpp instantiates
   their kernels.

   Contract: As for Real2 (radix_real_2_3.hpp). The passes of radix 8 and 6 have no twiddles:
   they run only where ido is 1.

   Needs: the layout (pffft_layout.hpp), PF_ALL and PF_PREFETCH (pass_policy.hpp), M_SQRT2 and
   M_SQRT1_2 (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

namespace {
/*
  The real radix-5 passes, forward and backward, a template of the layout
  L, as Real3: bodyf and bodyb with their i-loops rowsf and rowsb, the
  kernels radf5<F> and radb5<F> that a pass calls, and callf() and callb(),
  which pick them.
*/
template <class L> struct Real5
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the type of the kernels radf5<F> and radb5<F> */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1, const Scalar* wa2,
                      const Scalar* wa3, const Scalar* wa4);

  static ALWAYS_INLINE(void) rowsf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4, const int pf, const int even)
  {
    static const Scalar tr11 = (Scalar) 0.30901699437494742410;  /* cos(2*pi/5) = (sqrt(5)-1)/4 */
    static const Scalar ti11 = (Scalar) 0.95105651629515357212;  /* sin(2*pi/5) */
    static const Scalar tr12 = (Scalar) -0.80901699437494742410; /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
    static const Scalar ti12 = (Scalar) 0.58778525229247312917;  /* sin(4*pi/5) */
    static const Scalar minus_ti11 = (Scalar) -0.95105651629515357212;

#define cc_ref(a_1, a_2, a_3) cc[((a_3) * l1 + (a_2)) * ido + a_1]
#define ch_ref(a_1, a_2, a_3) ch[((a_3) * 5 + (a_2)) * ido + a_1]

    /* cc_ref and ch_ref count from 1 */
    const int ch_offset  = 1 + ido * 6;
    ch                  -= ch_offset;
    const int cc_offset  = 1 + ido * (1 + l1);
    cc                  -= cc_offset;

    const int idp2 = ido + 2;
    int       i; /* as in Real3::rowsf */
    for (int k = 1; k <= l1; ++k) {
      for (i = 3; i <= ido; i += 2) {
        const int ic = idp2 - i;
        PF_PREFETCH(pf, &ch_ref(i - 1, 1, k), 1);
        PF_PREFETCH(pf, &ch_ref(i - 1, 3, k), 1);
        PF_PREFETCH(pf, &ch_ref(i - 1, 5, k), 1);
        PF_PREFETCH(pf, &ch_ref(ic - 1, 2, k), -1);
        PF_PREFETCH(pf, &ch_ref(ic - 1, 4, k), -1);
        Reg dr2 = LD_PS1(wa1[i - 3]), di2 = LD_PS1(wa1[i - 2]);
        Reg dr3 = LD_PS1(wa2[i - 3]), di3 = LD_PS1(wa2[i - 2]);
        Reg dr4 = LD_PS1(wa3[i - 3]), di4 = LD_PS1(wa3[i - 2]);
        Reg dr5 = LD_PS1(wa4[i - 3]), di5 = LD_PS1(wa4[i - 2]);
        VCPLXMULCONJ(dr2, di2, cc_ref(i - 1, k, 2), cc_ref(i, k, 2));
        VCPLXMULCONJ(dr3, di3, cc_ref(i - 1, k, 3), cc_ref(i, k, 3));
        VCPLXMULCONJ(dr4, di4, cc_ref(i - 1, k, 4), cc_ref(i, k, 4));
        VCPLXMULCONJ(dr5, di5, cc_ref(i - 1, k, 5), cc_ref(i, k, 5));
        const Reg cr2        = VADD(dr2, dr5);
        const Reg ci5        = VSUB(dr5, dr2);
        const Reg cr5        = VSUB(di2, di5);
        const Reg ci2        = VADD(di2, di5);
        const Reg cr3        = VADD(dr3, dr4);
        const Reg ci4        = VSUB(dr4, dr3);
        const Reg cr4        = VSUB(di3, di4);
        const Reg ci3        = VADD(di3, di4);
        ch_ref(i - 1, 1, k)  = VADD(cc_ref(i - 1, k, 1), VADD(cr2, cr3));
        ch_ref(i, 1, k)      = VSUB(cc_ref(i, k, 1), VADD(ci2, ci3));
        const Reg tr2        = VADD(cc_ref(i - 1, k, 1), SVMADD(tr11, cr2, SVMUL(tr12, cr3)));
        const Reg ti2        = VSUB(cc_ref(i, k, 1), SVMADD(tr11, ci2, SVMUL(tr12, ci3)));
        const Reg tr3        = VADD(cc_ref(i - 1, k, 1), SVMADD(tr12, cr2, SVMUL(tr11, cr3)));
        const Reg ti3        = VSUB(cc_ref(i, k, 1), SVMADD(tr12, ci2, SVMUL(tr11, ci3)));
        const Reg tr5        = SVMADD(ti11, cr5, SVMUL(ti12, cr4));
        const Reg ti5        = SVMADD(ti11, ci5, SVMUL(ti12, ci4));
        const Reg tr4        = SVMSUB(ti11, cr4, SVMUL(ti12, cr5));
        const Reg ti4        = SVMSUB(ti11, ci4, SVMUL(ti12, ci5));
        ch_ref(i - 1, 3, k)  = VSUB(tr2, tr5);
        ch_ref(ic - 1, 2, k) = VADD(tr2, tr5);
        ch_ref(i, 3, k)      = VADD(ti2, ti5);
        ch_ref(ic, 2, k)     = VSUB(ti5, ti2);
        ch_ref(i - 1, 5, k)  = VSUB(tr3, tr4);
        ch_ref(ic - 1, 4, k) = VADD(tr3, tr4);
        ch_ref(i, 5, k)      = VADD(ti3, ti4);
        ch_ref(ic, 4, k)     = VSUB(ti4, ti3);
      }
      if (even) {
        /* the Nyquist terms x_j (see Real3): with
           W = exp(-i*pi/5), X0 = sum_j x_j W^j and X1 = sum_j x_j W^(3j) are
             Re X0 = x0 - cos(pi/5) (x4 - x1) + cos(2*pi/5) (x2 - x3),
             Im X0 = -sin(pi/5) (x1 + x4) - sin(2*pi/5) (x2 + x3),
             Re X1 = x0 + cos(2*pi/5) (x4 - x1) - cos(pi/5) (x2 - x3),
             Im X1 = sin(pi/5) (x2 + x3) - sin(2*pi/5) (x1 + x4),
           and X2 = x0 - x1 + x2 - x3 + x4. cos(pi/5) = -tr12, sin(pi/5) = ti12. */
        const Reg x0      = cc_ref(ido, k, 1);
        const Reg a       = VSUB(cc_ref(ido, k, 5), cc_ref(ido, k, 2)); /* x4 - x1 */
        const Reg b       = VSUB(cc_ref(ido, k, 3), cc_ref(ido, k, 4)); /* x2 - x3 */
        const Reg c       = VADD(cc_ref(ido, k, 2), cc_ref(ido, k, 5)); /* x1 + x4 */
        const Reg d       = VADD(cc_ref(ido, k, 3), cc_ref(ido, k, 4)); /* x2 + x3 */
        ch_ref(ido, 1, k) = VADD(x0, SVMADD(tr12, a, SVMUL(tr11, b)));
        ch_ref(1, 2, k)   = SVMSUB(ti12, c, SVMUL(minus_ti11, d));
        ch_ref(ido, 3, k) = VADD(x0, SVMADD(tr11, a, SVMUL(tr12, b)));
        ch_ref(1, 4, k)   = SVMSUB(ti11, c, SVMUL(ti12, d));
        ch_ref(ido, 5, k) = VADD(x0, VADD(a, b));
      }
    }
#undef cc_ref
#undef ch_ref
  }

  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4, const int pf)
  {
    static const Scalar tr11 = (Scalar) 0.30901699437494742410;  /* cos(2*pi/5) = (sqrt(5)-1)/4 */
    static const Scalar ti11 = (Scalar) 0.95105651629515357212;  /* sin(2*pi/5) */
    static const Scalar tr12 = (Scalar) -0.80901699437494742410; /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
    static const Scalar ti12 = (Scalar) 0.58778525229247312917;  /* sin(4*pi/5) */

#define cc_ref(a_1, a_2, a_3) cc[((a_3) * l1 + (a_2)) * ido + a_1]
#define ch_ref(a_1, a_2, a_3) ch[((a_3) * 5 + (a_2)) * ido + a_1]

    /* cc_ref and ch_ref count from 1 */
    const int ch_offset  = 1 + ido * 6;
    ch                  -= ch_offset;
    const int cc_offset  = 1 + ido * (1 + l1);
    cc                  -= cc_offset;

    int k; /* as i in Real3::rowsf */
    for (k = 1; k <= l1; ++k) {
      const Reg cr2     = VADD(cc_ref(1, k, 5), cc_ref(1, k, 2));
      const Reg ci5     = VSUB(cc_ref(1, k, 5), cc_ref(1, k, 2));
      const Reg cr3     = VADD(cc_ref(1, k, 4), cc_ref(1, k, 3));
      const Reg ci4     = VSUB(cc_ref(1, k, 4), cc_ref(1, k, 3));
      ch_ref(1, 1, k)   = VADD(cc_ref(1, k, 1), VADD(cr2, cr3));
      ch_ref(ido, 2, k) = VADD(cc_ref(1, k, 1), SVMADD(tr11, cr2, SVMUL(tr12, cr3)));
      ch_ref(1, 3, k)   = SVMADD(ti11, ci5, SVMUL(ti12, ci4));
      ch_ref(ido, 4, k) = VADD(cc_ref(1, k, 1), SVMADD(tr12, cr2, SVMUL(tr11, cr3)));
      ch_ref(1, 5, k)   = SVMSUB(ti11, ci4, SVMUL(ti12, ci5));
    }
    if (ido == 1) return;
    if (ido & 1) {
      rowsf(ido, l1, cc + cc_offset, ch + ch_offset, wa1, wa2, wa3, wa4, pf, 0);
    } else {
      rowsf(ido, l1, cc + cc_offset, ch + ch_offset, wa1, wa2, wa3, wa4, pf, 1);
    }
#undef cc_ref
#undef ch_ref
  }

  static ALWAYS_INLINE(void) rowsb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4, const int pf, const int even)
  {
    static const Scalar tr11 = (Scalar) 0.30901699437494742410;  /* cos(2*pi/5) = (sqrt(5)-1)/4 */
    static const Scalar ti11 = (Scalar) 0.95105651629515357212;  /* sin(2*pi/5) */
    static const Scalar tr12 = (Scalar) -0.80901699437494742410; /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
    static const Scalar ti12 = (Scalar) 0.58778525229247312917;  /* sin(4*pi/5) */
    static const Scalar minus_ti11 = (Scalar) -0.95105651629515357212;

#define cc_ref(a_1, a_2, a_3) cc[((a_3) * 5 + (a_2)) * ido + a_1]
#define ch_ref(a_1, a_2, a_3) ch[((a_3) * l1 + (a_2)) * ido + a_1]

    /* cc_ref and ch_ref count from 1 */
    const int ch_offset  = 1 + ido * (1 + l1);
    ch                  -= ch_offset;
    const int cc_offset  = 1 + ido * 6;
    cc                  -= cc_offset;

    const int idp2 = ido + 2;
    int       i; /* as in Real3::rowsf */
    for (int k = 1; k <= l1; ++k) {
      for (i = 3; i <= ido; i += 2) {
        const int ic = idp2 - i;
        PF_PREFETCH(pf, &ch_ref(i - 1, k, 1), 1);
        PF_PREFETCH(pf, &ch_ref(i - 1, k, 2), 1);
        PF_PREFETCH(pf, &ch_ref(i - 1, k, 3), 1);
        PF_PREFETCH(pf, &ch_ref(i - 1, k, 4), 1);
        PF_PREFETCH(pf, &ch_ref(i - 1, k, 5), 1);
        const Reg ti5       = VADD(cc_ref(i, 3, k), cc_ref(ic, 2, k));
        const Reg ti2       = VSUB(cc_ref(i, 3, k), cc_ref(ic, 2, k));
        const Reg ti4       = VADD(cc_ref(i, 5, k), cc_ref(ic, 4, k));
        const Reg ti3       = VSUB(cc_ref(i, 5, k), cc_ref(ic, 4, k));
        const Reg tr5       = VSUB(cc_ref(i - 1, 3, k), cc_ref(ic - 1, 2, k));
        const Reg tr2       = VADD(cc_ref(i - 1, 3, k), cc_ref(ic - 1, 2, k));
        const Reg tr4       = VSUB(cc_ref(i - 1, 5, k), cc_ref(ic - 1, 4, k));
        const Reg tr3       = VADD(cc_ref(i - 1, 5, k), cc_ref(ic - 1, 4, k));
        ch_ref(i - 1, k, 1) = VADD(cc_ref(i - 1, 1, k), VADD(tr2, tr3));
        ch_ref(i, k, 1)     = VADD(cc_ref(i, 1, k), VADD(ti2, ti3));
        const Reg cr2       = VADD(cc_ref(i - 1, 1, k), SVMADD(tr11, tr2, SVMUL(tr12, tr3)));
        const Reg ci2       = VADD(cc_ref(i, 1, k), SVMADD(tr11, ti2, SVMUL(tr12, ti3)));
        const Reg cr3       = VADD(cc_ref(i - 1, 1, k), SVMADD(tr12, tr2, SVMUL(tr11, tr3)));
        const Reg ci3       = VADD(cc_ref(i, 1, k), SVMADD(tr12, ti2, SVMUL(tr11, ti3)));
        const Reg cr5       = SVMADD(ti11, tr5, SVMUL(ti12, tr4));
        const Reg ci5       = SVMADD(ti11, ti5, SVMUL(ti12, ti4));
        const Reg cr4       = SVMSUB(ti11, tr4, SVMUL(ti12, tr5));
        const Reg ci4       = SVMSUB(ti11, ti4, SVMUL(ti12, ti5));
        Reg       dr3       = VSUB(cr3, ci4);
        Reg       dr4       = VADD(cr3, ci4);
        Reg       di3       = VADD(ci3, cr4);
        Reg       di4       = VSUB(ci3, cr4);
        Reg       dr5       = VADD(cr2, ci5);
        Reg       dr2       = VSUB(cr2, ci5);
        Reg       di5       = VSUB(ci2, cr5);
        Reg       di2       = VADD(ci2, cr5);
        VCPLXMUL(dr2, di2, LD_PS1(wa1[i - 3]), LD_PS1(wa1[i - 2]));
        VCPLXMUL(dr3, di3, LD_PS1(wa2[i - 3]), LD_PS1(wa2[i - 2]));
        VCPLXMUL(dr4, di4, LD_PS1(wa3[i - 3]), LD_PS1(wa3[i - 2]));
        VCPLXMUL(dr5, di5, LD_PS1(wa4[i - 3]), LD_PS1(wa4[i - 2]));

        ch_ref(i - 1, k, 2) = dr2;
        ch_ref(i, k, 2)     = di2;
        ch_ref(i - 1, k, 3) = dr3;
        ch_ref(i, k, 3)     = di3;
        ch_ref(i - 1, k, 4) = dr4;
        ch_ref(i, k, 4)     = di4;
        ch_ref(i - 1, k, 5) = dr5;
        ch_ref(i, k, 5)     = di5;
      }
      if (even) {
        /* the Nyquist terms, from X0, X1 and X2 (see Real3):
             x0 = 2 Re X0 + 2 Re X1 + X2,
             x1, x4 = -+(X2 - 2 cos(pi/5) Re X0 + 2 cos(2*pi/5) Re X1)
                      - 2 sin(pi/5) Im X0 - 2 sin(2*pi/5) Im X1,
             x2, x3 = +-(X2 + 2 cos(2*pi/5) Re X0 - 2 cos(pi/5) Re X1)
                      - 2 sin(2*pi/5) Im X0 + 2 sin(pi/5) Im X1 */
        const Reg q       = cc_ref(ido, 5, k);
        const Reg r0      = VADD(cc_ref(ido, 1, k), cc_ref(ido, 1, k));
        const Reg i0      = VADD(cc_ref(1, 2, k), cc_ref(1, 2, k));
        const Reg r1      = VADD(cc_ref(ido, 3, k), cc_ref(ido, 3, k));
        const Reg i1      = VADD(cc_ref(1, 4, k), cc_ref(1, 4, k));
        const Reg p1      = VADD(q, SVMADD(tr12, r0, SVMUL(tr11, r1)));
        const Reg p2      = VADD(q, SVMADD(tr11, r0, SVMUL(tr12, r1)));
        const Reg s1      = SVMSUB(ti12, i0, SVMUL(minus_ti11, i1));
        const Reg s2      = SVMSUB(ti11, i0, SVMUL(ti12, i1));
        ch_ref(ido, k, 1) = VADD(q, VADD(r0, r1));
        ch_ref(ido, k, 2) = VSUB(s1, p1);
        ch_ref(ido, k, 3) = VADD(s2, p2);
        ch_ref(ido, k, 4) = VSUB(s2, p2);
        ch_ref(ido, k, 5) = VADD(s1, p1);
      }
    }
#undef cc_ref
#undef ch_ref
  }

  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4, const int pf)
  {
    static const Scalar tr11 = (Scalar) 0.30901699437494742410;  /* cos(2*pi/5) = (sqrt(5)-1)/4 */
    static const Scalar ti11 = (Scalar) 0.95105651629515357212;  /* sin(2*pi/5) */
    static const Scalar tr12 = (Scalar) -0.80901699437494742410; /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
    static const Scalar ti12 = (Scalar) 0.58778525229247312917;  /* sin(4*pi/5) */

#define cc_ref(a_1, a_2, a_3) cc[((a_3) * 5 + (a_2)) * ido + a_1]
#define ch_ref(a_1, a_2, a_3) ch[((a_3) * l1 + (a_2)) * ido + a_1]

    /* cc_ref and ch_ref count from 1 */
    const int ch_offset  = 1 + ido * (1 + l1);
    ch                  -= ch_offset;
    const int cc_offset  = 1 + ido * 6;
    cc                  -= cc_offset;

    int k; /* as i in Real3::rowsf */
    for (k = 1; k <= l1; ++k) {
      const Reg ti5   = VADD(cc_ref(1, 3, k), cc_ref(1, 3, k));
      const Reg ti4   = VADD(cc_ref(1, 5, k), cc_ref(1, 5, k));
      const Reg tr2   = VADD(cc_ref(ido, 2, k), cc_ref(ido, 2, k));
      const Reg tr3   = VADD(cc_ref(ido, 4, k), cc_ref(ido, 4, k));
      ch_ref(1, k, 1) = VADD(cc_ref(1, 1, k), VADD(tr2, tr3));
      const Reg cr2   = VADD(cc_ref(1, 1, k), SVMADD(tr11, tr2, SVMUL(tr12, tr3)));
      const Reg cr3   = VADD(cc_ref(1, 1, k), SVMADD(tr12, tr2, SVMUL(tr11, tr3)));
      const Reg ci5   = SVMADD(ti11, ti5, SVMUL(ti12, ti4));
      const Reg ci4   = SVMSUB(ti11, ti4, SVMUL(ti12, ti5));
      ch_ref(1, k, 2) = VSUB(cr2, ci5);
      ch_ref(1, k, 3) = VSUB(cr3, ci4);
      ch_ref(1, k, 4) = VADD(cr3, ci4);
      ch_ref(1, k, 5) = VADD(cr2, ci5);
    }
    if (ido == 1) return;
    if (ido & 1) {
      rowsb(ido, l1, cc + cc_offset, ch + ch_offset, wa1, wa2, wa3, wa4, pf, 0);
    } else {
      rowsb(ido, l1, cc + cc_offset, ch + ch_offset, wa1, wa2, wa3, wa4, pf, 1);
    }
#undef cc_ref
#undef ch_ref
  }

  template <int F>
  static NEVER_INLINE(void) radf5(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar* wa4)
  {
    bodyf(ido, l1, cc, ch, wa1, wa2, wa3, wa4, F);
  }
  template <int F>
  static NEVER_INLINE(void) radb5(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar* wa4)
  {
    bodyb(ido, l1, cc, ch, wa1, wa2, wa3, wa4, F);
  }

  /* the forward (backward) kernel <PF_ALL> if pf has PF_ALL and the layout
     prefetches, else <0> */
  static ALWAYS_INLINE(void) callf([[maybe_unused]] int pf, int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2,
                                   const Scalar* wa3, const Scalar* wa4)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) radf5<PF_ALL>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
      else radf5<0>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    } else {
      radf5<0>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    }
  }
  static ALWAYS_INLINE(void) callb([[maybe_unused]] int pf, int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2,
                                   const Scalar* wa3, const Scalar* wa4)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) radb5<PF_ALL>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
      else radb5<0>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    } else {
      radb5<0>(ido, l1, cc, ch, wa1, wa2, wa3, wa4);
    }
  }
};

/*
  Real radix-8 passes, forward and backward, only for ido == 1.

  factorize_real puts a factor 8 only last, in place of the lone 2 and a 4.
  That factor's pass is the first of rfftf1_ps and the last of rfftb1_ps,
  where ido == 1, so it takes no twiddles: one pass fewer over the data,
  and the radix-2 pass that goes away is the one with the largest ido,
  with twiddles. For each k, the 8 legs are the real vectors cc[k + j*l1]
  (forward input, backward output), and the half-complex block
  X0, Re X1, Im X1, Re X2, Im X2, Re X3, Im X3, X4 at 8*k (forward
  output, backward input), as radf4 lays out X0, Re X1, Im X1, X2.

  A template of the layout L, as Real2. The backward pass writes 8 output
  streams (6 with radix 6), l1 vectors apart, which it prefetches on x86 as
  passf8 does (see PF_PREFETCH): bodyb is its loop, radb8<F> the kernels
  with the flags F, and callb() picks one. The forward pass writes a single
  stream, 8 (6) vectors per k, and reads the 8 (6), which the hardware
  prefetchers follow, so radf8 is its only kernel, without flags, and a
  pass calls it directly.
*/
template <class L> struct Real8
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the type of the kernels radf8 and radb8<F> */
  using Kernel = void(int l1, const Vec* cc, Vec* ch);

  static NEVER_INLINE(void) radf8(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2; /* -sin(pi/4) = -1/sqrt(2) */
    const Vec* RESTRICT cc_end      = cc + l1;
    while (cc < cc_end) {
      const Reg x0 = cc[0], x1 = cc[1 * l1], x2 = cc[2 * l1], x3 = cc[3 * l1];
      const Reg x4 = cc[4 * l1], x5 = cc[5 * l1], x6 = cc[6 * l1], x7 = cc[7 * l1];
      /* the even outputs are the DFT-4 of the sums at stride 4 */
      const Reg a0 = VADD(x0, x4), a1 = VADD(x1, x5), a2 = VADD(x2, x6), a3 = VADD(x3, x7);
      /* the odd ones that of the differences times W8^j */
      const Reg b0 = VSUB(x0, x4), b1 = VSUB(x1, x5), b2 = VSUB(x2, x6), b3 = VSUB(x3, x7);
      const Reg s02 = VADD(a0, a2), s13 = VADD(a1, a3);
      const Reg t1  = SVMUL(minus_hsqt2, VSUB(b3, b1));
      const Reg t2  = SVMUL(minus_hsqt2, VADD(b1, b3));
      ch[0]         = VADD(s02, s13); /* X0 */
      ch[1]         = VADD(b0, t1);   /* Re X1 */
      ch[2]         = VSUB(t2, b2);   /* Im X1 */
      ch[3]         = VSUB(a0, a2);   /* Re X2 */
      ch[4]         = VSUB(a3, a1);   /* Im X2 */
      ch[5]         = VSUB(b0, t1);   /* Re X3 */
      ch[6]         = VADD(b2, t2);   /* Im X3 */
      ch[7]         = VSUB(s02, s13); /* X4 */
      cc           += 1;
      ch           += 8;
    }
  }

  static ALWAYS_INLINE(void) bodyb(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, const int pf)
  {
    static const Scalar two    = 2;
    static const Scalar sqrt2  = (Scalar) M_SQRT2;
    Vec* RESTRICT       ch_end = ch + l1;
    while (ch < ch_end) {
      PF_PREFETCH(pf, ch + 0 * l1, 1);
      PF_PREFETCH(pf, ch + 1 * l1, 1);
      PF_PREFETCH(pf, ch + 2 * l1, 1);
      PF_PREFETCH(pf, ch + 3 * l1, 1);
      PF_PREFETCH(pf, ch + 4 * l1, 1);
      PF_PREFETCH(pf, ch + 5 * l1, 1);
      PF_PREFETCH(pf, ch + 6 * l1, 1);
      PF_PREFETCH(pf, ch + 7 * l1, 1);
      const Reg x0 = cc[0], r1 = cc[1], i1 = cc[2], r2 = cc[3];
      const Reg i2 = cc[4], r3 = cc[5], i3 = cc[6], x4 = cc[7];
      /* x_j = e_j + o_j, x_{j+4} = e_j - o_j: e_j from X0, X2, X4 and
         o_j from X1, X3 */
      const Reg s = VADD(x0, x4), d = VSUB(x0, x4);
      const Reg r2x2 = SVMUL(two, r2), i2x2 = SVMUL(two, i2);
      const Reg e0 = VADD(s, r2x2), e2 = VSUB(s, r2x2);
      const Reg e1 = VSUB(d, i2x2), e3 = VADD(d, i2x2);
      const Reg p = VSUB(r1, r3), q = VADD(i1, i3);
      const Reg o0  = SVMUL(two, VADD(r1, r3));
      const Reg o2  = SVMUL(two, VSUB(i3, i1));
      const Reg o1  = SVMUL(sqrt2, VSUB(p, q));
      const Reg o3  = SVMUL(sqrt2, VADD(p, q)); /* minus o_3 */
      ch[0 * l1]    = VADD(e0, o0);
      ch[4 * l1]    = VSUB(e0, o0);
      ch[1 * l1]    = VADD(e1, o1);
      ch[5 * l1]    = VSUB(e1, o1);
      ch[2 * l1]    = VADD(e2, o2);
      ch[6 * l1]    = VSUB(e2, o2);
      ch[3 * l1]    = VSUB(e3, o3);
      ch[7 * l1]    = VADD(e3, o3);
      cc           += 8;
      ch           += 1;
    }
  }

  template <int F>
  static NEVER_INLINE(void) radb8(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyb(l1, cc, ch, F);
  }

  /* radb8<PF_ALL> if pf has PF_ALL and the layout prefetches, else
     radb8<0> */
  static ALWAYS_INLINE(void) callb([[maybe_unused]] int pf, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) radb8<PF_ALL>(l1, cc, ch);
      else radb8<0>(l1, cc, ch);
    } else {
      radb8<0>(l1, cc, ch);
    }
  }
};

/*
  Real radix-6 passes, forward and backward, only for ido == 1.

  factorize_real puts a factor 6 only last, in place of the lone 2 and a 3,
  where the transform is small (see there). The layout is that of the 8
  above: legs cc[k + j*l1], half-complex block X0, Re X1, Im X1, Re X2,
  Im X2, X3 at 6*k.

  2 and 3 are coprime, so the 6-point DFT is a 2-point DFT on each of the
  pairs (x0, x3), (x2, x5), (x4, x1) followed by a 3-point DFT on the
  sums and one on the differences, with no twiddles in between (Good-Thomas:
  input index 3*j1 + 2*j2, output index 3*k1 + 4*k2, mod 6). The sums give
  X0, X4, X2 and the differences X3, X1, X5, of which only X0..X3 are
  stored. That is 12 adds, 2 multiply-adds and 2 multiplies each way. The
  direct real 6-point DFT with the symmetric sums x_j +- x_{6-j} costs the
  same; the Cooley-Tukey 2x3 split would add twiddles by W6^j.

  A template of the layout L, as Real8.
*/
template <class L> struct Real6
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the type of the kernels radf6 and radb6<F> */
  using Kernel = void(int l1, const Vec* cc, Vec* ch);

  static NEVER_INLINE(void) radf6(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    static const Scalar taur   = (Scalar) -0.5;                   /* cos(2*pi/3) */
    static const Scalar taui   = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    const Vec* RESTRICT cc_end = cc + l1;
    while (cc < cc_end) {
      const Reg x0 = cc[0], x1 = cc[1 * l1], x2 = cc[2 * l1];
      const Reg x3 = cc[3 * l1], x4 = cc[4 * l1], x5 = cc[5 * l1];
      /* the 2-point DFTs, in Good-Thomas order */
      const Reg u0 = VADD(x0, x3), u1 = VADD(x2, x5), u2 = VADD(x4, x1);
      const Reg v0 = VSUB(x0, x3), v1 = VSUB(x2, x5), v2 = VSUB(x4, x1);
      /* the 3-point DFTs: of u into X0, X4 = conj(X2); of v into X3, X1 */
      const Reg su = VADD(u1, u2), sv = VADD(v1, v2);
      ch[0]  = VADD(u0, su);              /* X0 */
      ch[1]  = SVMADD(taur, sv, v0);      /* Re X1 */
      ch[2]  = SVMUL(taui, VSUB(v2, v1)); /* Im X1 */
      ch[3]  = SVMADD(taur, su, u0);      /* Re X2 */
      ch[4]  = SVMUL(taui, VSUB(u1, u2)); /* Im X2 */
      ch[5]  = VADD(v0, sv);              /* X3 */
      cc    += 1;
      ch    += 6;
    }
  }

  static ALWAYS_INLINE(void) bodyb(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, const int pf)
  {
    static const Scalar two    = 2;
    static const Scalar sqrt3  = (Scalar) 1.7320508075688772935; /* 2*sin(2*pi/3) = sqrt(3) */
    Vec* RESTRICT       ch_end = ch + l1;
    while (ch < ch_end) {
      PF_PREFETCH(pf, ch + 0 * l1, 1);
      PF_PREFETCH(pf, ch + 1 * l1, 1);
      PF_PREFETCH(pf, ch + 2 * l1, 1);
      PF_PREFETCH(pf, ch + 3 * l1, 1);
      PF_PREFETCH(pf, ch + 4 * l1, 1);
      PF_PREFETCH(pf, ch + 5 * l1, 1);
      const Reg x0 = cc[0], r1 = cc[1], i1 = cc[2];
      const Reg r2 = cc[3], i2 = cc[4], x3 = cc[5];
      /* the inverse 3-point DFTs, of X0, X4, X2 into u and of X3, X1, X5
         into v, then the 2-point ones into the legs in Good-Thomas order */
      const Reg u0 = SVMADD(two, r2, x0), a = VSUB(x0, r2), b = SVMUL(sqrt3, i2);
      const Reg v0 = SVMADD(two, r1, x3), c = VSUB(x3, r1), d = SVMUL(sqrt3, i1);
      const Reg u1 = VADD(a, b), u2 = VSUB(a, b);
      const Reg v1 = VSUB(c, d), v2 = VADD(c, d);
      ch[0 * l1]  = VADD(u0, v0);
      ch[3 * l1]  = VSUB(u0, v0);
      ch[2 * l1]  = VADD(u1, v1);
      ch[5 * l1]  = VSUB(u1, v1);
      ch[4 * l1]  = VADD(u2, v2);
      ch[1 * l1]  = VSUB(u2, v2);
      cc         += 6;
      ch         += 1;
    }
  }

  template <int F>
  static NEVER_INLINE(void) radb6(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    bodyb(l1, cc, ch, F);
  }

  /* radb6<PF_ALL> if pf has PF_ALL and the layout prefetches, else
     radb6<0> */
  static ALWAYS_INLINE(void) callb([[maybe_unused]] int pf, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) radb6<PF_ALL>(l1, cc, ch);
      else radb6<0>(l1, cc, ch);
    } else {
      radb6<0>(l1, cc, ch);
    }
  }
};
} /* namespace */
