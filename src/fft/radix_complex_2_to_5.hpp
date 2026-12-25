/* The complex passes of radix 2, 3, 4 and 5, which have twiddles: Cplx2, Cplx3, Cplx4 and
   Cplx5, with their four-lane kernels. The comment of Cplx3 explains the structure of all pass
   templates.

   Contract: A pass reads l1*ip*ido vectors from cc and writes as many to ch, for the radix ip.
   The two arrays do not overlap. In the complex passes ido counts vectors, so it is twice the
   number of complex ones. passb4_il is a last pass that writes its output interleaved;
   instances.hpp instantiates it.

   Needs: the layout (pffft_layout.hpp), the flags and PF_PREFETCH (pass_policy.hpp), the
   operations on two vectors per register (butterflies.hpp).

   License: see pffft_priv_impl.hpp. */

namespace {
/*
  The complex radix-2 pass, forward (fsign = -1) and backward (+1), a
  template of the layout L (pffft_layout.hpp). passf2 is its only kernel,
  without flags (PF_ALL, ...), so a pass calls it directly. fsign is only a
  factor of the twiddles here, and stays a variable.
*/
template <class L> struct Cplx2
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the type of the kernel */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1, Scalar fsign);

  static NEVER_INLINE(void) passf2(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, Scalar fsign)
  {
    const int l1ido = l1 * ido;
    if (ido <= 2) {
      for (int k = 0; k < l1ido; k += ido, ch += ido, cc += 2 * ido) {
        const Vec* cc1 = cc + ido;
        Vec*       ch1 = ch + l1ido;
        ch[0]          = VADD(cc[0], cc1[0]);
        ch1[0]         = VSUB(cc[0], cc1[0]);
        ch[1]          = VADD(cc[1], cc1[1]);
        ch1[1]         = VSUB(cc[1], cc1[1]);
      }
    } else {
      for (int k = 0; k < l1ido; k += ido, ch += ido, cc += 2 * ido) {
        const Vec* cc1 = cc + ido;
        Vec*       ch1 = ch + l1ido;
        for (int i = 0; i < ido - 1; i += 2) {
          Reg       dr1 = VSUB(cc[i], cc1[i]);
          Reg       di1 = VSUB(cc[i + 1], cc1[i + 1]);
          const Reg wr  = LD_PS1(wa1[i]);
          const Reg wi  = VMUL(LD_PS1(fsign), LD_PS1(wa1[i + 1]));
          ch[i]         = VADD(cc[i], cc1[i]);
          ch[i + 1]     = VADD(cc[i + 1], cc1[i + 1]);
          VCPLXMUL(dr1, di1, wr, wi);
          ch1[i]     = dr1;
          ch1[i + 1] = di1;
        }
      }
    }
  }
};
/* instantiated here for its place in the object (see pffft_priv_impl.hpp) */
template Cplx2<SimdLayout>::Kernel Cplx2<SimdLayout>::passf2;
} /* namespace */

/*
  passf3 and passb3 has been merged here (Cplx3), fsign = -1 for passf3, +1 for passb3

  The radix-3/5 twiddle constants are written as full-precision double literals
  without an 'f' suffix, for the copies whose Scalar is double. In single
  precision the values round to the same floats as literals with the suffix.

  ido == 2 (one complex vector per leg) is the last pass of a complex
  transform whose Ncvec has no factor 4, which is only possible with
  one lane (factorize_complex). The loop then runs once per k, with the
  twiddles 1 and 0 that pass_twiddles_complex writes for the first element
  of each leg.
*/
namespace {
/*
  The complex radix-3 pass, a template of the layout L (pffft_layout.hpp):
  body is its loop, which takes the sign fsign (-1 forward, +1 backward)
  and the flags pf of the pass (PF_ALL: the prefetches); passf3<F>, out
  of line, is the kernel that a pass calls, which takes fsign and inlines
  body with its sign and the flags F as constants, so that fsign*wa[i+1]
  of the twiddles is a negation or nothing, as in passf4;
  call() picks passf3<F> for the flags pf of the pass. body takes the
  sign and the flags as arguments, not as template parameters: the
  compilers then optimise one body before they inline it, as they did the
  loop function before it, and make the same code of it (as template
  parameters they are constants before then, and Clang makes other code
  of the kernels that branch on the flags). The
  out-of-line kernels of a family are named after it, so that the tools
  that pair functions by name (benchmarks/symbols.py) tell the families
  apart.
*/
template <class L> struct Cplx3
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the type of the kernels passf3<F> */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1, const Scalar* wa2,
                      Scalar fsign);

  /* the radix-3 butterfly of Cplx3::body and SplitTop::bfly3 for one element: its inputs
     c[j*s], c[j*s + 1] (j = 0..2), its twiddles w1, w2 (re, im); output j to d[j*ds],
     d[j*ds + 1]. c and d are not RESTRICT, as in Cplx5::bfly. */
  static ALWAYS_INLINE(void) bfly(const Vec* c, int s, const Scalar* w1, const Scalar* w2,
                                  const Scalar fsign, Vec* d, int ds)
  {
    static const Scalar taur = (Scalar) -0.5;                    /* cos(2*pi/3)   */
    const Scalar taui = (Scalar) 0.86602540378443864676 * fsign; /* sin(2*pi/3) = sqrt(3)/2 */
    const Reg    tr1  = VADD(c[s], c[2 * s]);
    const Reg    cr1  = SVMADD(taur, tr1, c[0]);
    d[0]              = VADD(c[0], tr1);
    const Reg ti1     = VADD(c[s + 1], c[2 * s + 1]);
    const Reg ci1     = SVMADD(taur, ti1, c[1]);
    d[1]              = VADD(c[1], ti1);
    const Reg    cr2  = SVMUL(taui, VSUB(c[s], c[2 * s]));
    const Reg    ci2  = SVMUL(taui, VSUB(c[s + 1], c[2 * s + 1]));
    Reg          dr1  = VSUB(cr1, ci2);
    Reg          dr2  = VADD(cr1, ci2);
    Reg          di1  = VADD(ci1, cr2);
    Reg          di2  = VSUB(ci1, cr2);
    const Scalar wr1 = w1[0], wi1 = fsign * w1[1];
    const Scalar wr2 = w2[0], wi2 = fsign * w2[1];
    VCPLXMUL(dr1, di1, LD_PS1(wr1), LD_PS1(wi1));
    d[ds]     = dr1;
    d[ds + 1] = di1;
    VCPLXMUL(dr2, di2, LD_PS1(wr2), LD_PS1(wi2));
    d[2 * ds]     = dr2;
    d[2 * ds + 1] = di2;
  }

  static ALWAYS_INLINE(void) body(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar fsign,
                                  const int pf)
  {
    const int l1ido = l1 * ido;
    assert(ido >= 2);
    for (int k = 0; k < l1ido; k += ido, cc += 3 * ido, ch += ido) {
      for (int i = 0; i < ido - 1; i += 2) {
        PF_PREFETCH(pf, ch + i, 1);
        PF_PREFETCH(pf, ch + i + l1ido, 1);
        PF_PREFETCH(pf, ch + i + 2 * l1ido, 1);
        bfly(cc + i, ido, wa1 + i, wa2 + i, fsign, ch + i, l1ido);
      }
    }
  }

  template <int F>
  static NEVER_INLINE(void) passf3(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, Scalar fsign)
  {
    if (fsign < 0) {
      body(ido, l1, cc, ch, wa1, wa2, -1, F);
    } else {
      body(ido, l1, cc, ch, wa1, wa2, +1, F);
    }
  }

  /* passf3<PF_ALL> if pf has PF_ALL and the layout prefetches, else
     passf3<0> */
  static ALWAYS_INLINE(void) call([[maybe_unused]] int pf, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2,
                                  Scalar fsign)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) passf3<PF_ALL>(ido, l1, cc, ch, wa1, wa2, fsign);
      else passf3<0>(ido, l1, cc, ch, wa1, wa2, fsign);
    } else {
      passf3<0>(ido, l1, cc, ch, wa1, wa2, fsign);
    }
  }
};
/* the kernels, instantiated where the functions they replace stood: as
   instances made after everything else, gcc folds and clones them
   otherwise than it did those functions. The list has every kernel that a
   call() can pick; one that it does not pick in this copy leaves no code */
template Cplx3<SimdLayout>::Kernel Cplx3<SimdLayout>::passf3<0>;
template Cplx3<SimdLayout>::Kernel Cplx3<SimdLayout>::passf3<PF_ALL>;
} /* namespace */

namespace {
/*
  The complex radix-4 pass, a template of the layout L, as Cplx3: body
  picks the loop for the flags pf of the pass, passf4<F> is the
  out-of-line kernel, which takes fsign and inlines body with its sign and
  the flags F (VADD_FSIGN and VSUB_FSIGN are then one VADD or VSUB, and
  gcc and clang make the twiddles' fsign*wa a negation), and call() picks
  the kernel for the pass. The kernels built are those that call() can
  pick, instantiated after the struct:

    passf4<0>                    the plain loop
    passf4<PF_ALL>               with the prefetches (L::prefetch)
    passf4<PF_LINES>, + PF_ALL   whole-line stores (L::whole_lines)
    passf4<PF_ROWS>, + PF_ALL    the row kernels (L::wide)
    passf4<PF_RI4>, + PF_ALL, + PF_LINES, + both
                                 the [re | im] kernels of the last pass
                                 (ido == 2; L::wide)
*/
template <class L> struct Cplx4
{
  using Ops     = typename L::Ops;
  using Vec     = typename L::Vec;
  using Reg     = typename L::Reg;
  using Scalar  = typename L::Scalar;
  using WideVec = typename L::WideVec;
  /* the types of the kernels passf4<F>, and of passb4_il */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1, const Scalar* wa2,
                      const Scalar* wa3, Scalar fsign);
  using KernelIl = void(int l1, const Vec* cc, Vec* ch, int pf);

  /* the radix-4 butterfly of Cplx4::body (and SplitTop::bfly4) for one element:
     its inputs c[j*s], c[j*s + 1] (j = 0..3), its twiddles w1..w3 (re, im);
     output j to d[j*ds], d[j*ds + 1], each stored as soon as it is computed
     (the plain loops store into ch, the whole-line ones into a local block) */
  static ALWAYS_INLINE(void) bfly(const Vec* RESTRICT c, int s, const Scalar* w1, const Scalar* w2,
                                  const Scalar* w3, const Scalar fsign, Vec* RESTRICT d, int ds)
  {
    const Reg tr1 = VSUB(c[0], c[2 * s + 0]);
    const Reg tr2 = VADD(c[0], c[2 * s + 0]);
    const Reg ti1 = VSUB(c[1], c[2 * s + 1]);
    const Reg ti2 = VADD(c[1], c[2 * s + 1]);
    const Reg tr4 = VSUB(c[3 * s + 1], c[1 * s + 1]); /* times fsign below */
    const Reg ti4 = VSUB(c[1 * s + 0], c[3 * s + 0]);
    const Reg tr3 = VADD(c[s + 0], c[3 * s + 0]);
    const Reg ti3 = VADD(c[s + 1], c[3 * s + 1]);

    d[0]    = VADD(tr2, tr3);
    Reg cr2 = VSUB(tr2, tr3);
    d[1]    = VADD(ti2, ti3);
    Reg ci2 = VSUB(ti2, ti3);

    Reg          cr1 = VADD_FSIGN(tr1, tr4);
    Reg          cr3 = VSUB_FSIGN(tr1, tr4);
    Reg          ci1 = VADD_FSIGN(ti1, ti4);
    Reg          ci3 = VSUB_FSIGN(ti1, ti4);
    const Scalar wr1 = w1[0];
    const Scalar wi1 = fsign * w1[1];
    VCPLXMUL(cr1, ci1, LD_PS1(wr1), LD_PS1(wi1));
    const Scalar wr2 = w2[0];
    const Scalar wi2 = fsign * w2[1];
    d[ds]            = cr1;
    d[ds + 1]        = ci1;

    VCPLXMUL(cr2, ci2, LD_PS1(wr2), LD_PS1(wi2));
    const Scalar wr3 = w3[0];
    const Scalar wi3 = fsign * w3[1];
    d[2 * ds]        = cr2;
    d[2 * ds + 1]    = ci2;

    VCPLXMUL(cr3, ci3, LD_PS1(wr3), LD_PS1(wi3));
    d[3 * ds]     = cr3;
    d[3 * ds + 1] = ci3;
  }

  /* the butterfly of Cplx4::body with ido == 2 (no twiddles) for the block c:
     output j to d[j*ds], d[j*ds + 1] */
  static ALWAYS_INLINE(void) bfly2(const Vec* RESTRICT c, const Scalar fsign, Vec* RESTRICT d,
                                   int ds)
  {
    constexpr int ido = 2;
    const Reg     tr1 = VSUB(c[0], c[2 * ido + 0]);
    const Reg     tr2 = VADD(c[0], c[2 * ido + 0]);
    const Reg     ti1 = VSUB(c[1], c[2 * ido + 1]);
    const Reg     ti2 = VADD(c[1], c[2 * ido + 1]);
    const Reg     ti4 = VSUB(c[1 * ido + 0], c[3 * ido + 0]); /* times fsign below */
    const Reg     tr4 = VSUB(c[3 * ido + 1], c[1 * ido + 1]);
    const Reg     tr3 = VADD(c[ido + 0], c[3 * ido + 0]);
    const Reg     ti3 = VADD(c[ido + 1], c[3 * ido + 1]);

    d[0]          = VADD(tr2, tr3);
    d[1]          = VADD(ti2, ti3);
    d[ds]         = VADD_FSIGN(tr1, tr4);
    d[ds + 1]     = VADD_FSIGN(ti1, ti4);
    d[2 * ds]     = VSUB(tr2, tr3);
    d[2 * ds + 1] = VSUB(ti2, ti3);
    d[3 * ds]     = VSUB_FSIGN(tr1, tr4);
    d[3 * ds + 1] = VSUB_FSIGN(ti1, ti4);
  }

  /* Cplx4::body with e elements per step (a constant): 1, or 2 with PF_LINES
     and 16-byte vectors, so that each output stream gets 4 consecutive vectors,
     a whole 64-byte line, at a time (with 32-byte vectors one element already
     is one). With ido == 2 the elements are those of e consecutive k. */
  static ALWAYS_INLINE(void) steps(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar fsign, const int pf, const int e)
  {
    const int l1ido = l1 * ido;
    /* with e == 2: the outputs of the step's two elements (here, not in
       the loops, where GCC picks another loop test) */
    Reg o[8], q[8];
    if (ido == 2) {
      for (int k = 0; k < l1ido; k += e * ido, ch += e * ido, cc += 4 * e * ido) {
        PF_PREFETCH(pf, ch, 1);
        PF_PREFETCH(pf, ch + 1 * l1ido, 1);
        PF_PREFETCH(pf, ch + 2 * l1ido, 1);
        PF_PREFETCH(pf, ch + 3 * l1ido, 1);
        if (e == 1) {
          bfly2(cc, fsign, ch, l1ido);
          continue;
        }
        bfly2(cc, fsign, o, 2);
        bfly2(cc + 4 * ido, fsign, q, 2);
        for (int j = 0; j < 4; ++j) {
          ch[j * l1ido]     = o[2 * j];
          ch[j * l1ido + 1] = o[2 * j + 1];
          ch[j * l1ido + 2] = q[2 * j];
          ch[j * l1ido + 3] = q[2 * j + 1];
        }
      }
      return;
    }
    for (int k = 0; k < l1ido; k += ido, ch += ido, cc += 4 * ido) {
      for (int i = 0; i < ido - 1; i += 2 * e) {
        PF_PREFETCH(pf, ch + i, 1);
        PF_PREFETCH(pf, ch + i + 1 * l1ido, 1);
        PF_PREFETCH(pf, ch + i + 2 * l1ido, 1);
        PF_PREFETCH(pf, ch + i + 3 * l1ido, 1);
        if (e == 1) {
          bfly(cc + i, ido, wa1 + i, wa2 + i, wa3 + i, fsign, ch + i, l1ido);
          continue;
        }
        bfly(cc + i, ido, wa1 + i, wa2 + i, wa3 + i, fsign, o, 2);
        bfly(cc + i + 2, ido, wa1 + i + 2, wa2 + i + 2, wa3 + i + 2, fsign, q, 2);
        for (int j = 0; j < 4; ++j) {
          ch[i + j * l1ido]     = o[2 * j];
          ch[i + j * l1ido + 1] = o[2 * j + 1];
          ch[i + j * l1ido + 2] = q[2 * j];
          ch[i + j * l1ido + 3] = q[2 * j + 1];
        }
      }
    }
  }

  /* Cplx4::body for ido > 2 and an even l1: the same row of the blocks k and
     k+1 in each register (see L::wide). Input j of element i/2 of block k is
     cc[i + j*ido], of block k+1 cc[i + (j+4)*ido]; output j goes to
     ch[i + j*l1ido], of block k+1 to ch[i + j*l1ido + ido]. The loop steps only three input and
     four output pointers and addresses all sixteen streams from them, so that no address has to be
     reloaded from the stack. */
  static ALWAYS_INLINE(void) rows2(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar fsign, const int pf)
  {
    const int l1ido = l1 * ido;
    for (int k = 0; k < l1ido; k += 2 * ido, ch += 2 * ido, cc += 8 * ido) {
      /* the rows 0, 3 and 6 of the eight of the blocks k and k+1 */
      const Vec* x0 = cc;
      const Vec* x3 = cc + 3 * ido;
      const Vec* x6 = cc + 6 * ido;
      Vec*       y0 = ch;
      Vec*       y1 = ch + l1ido;
      Vec*       y2 = ch + 2 * l1ido;
      Vec*       y3 = ch + 3 * l1ido;
      for (int i  = 0; i < ido - 1;
           i += 2, x0 += 2, x3 += 2, x6 += 2, y0 += 2, y1 += 2, y2 += 2, y3 += 2)
      {
        PF_PREFETCH(pf, y0, 1);
        PF_PREFETCH(pf, y0 + ido, 1);
        PF_PREFETCH(pf, y1, 1);
        PF_PREFETCH(pf, y1 + ido, 1);
        PF_PREFETCH(pf, y2, 1);
        PF_PREFETCH(pf, y2 + ido, 1);
        PF_PREFETCH(pf, y3, 1);
        PF_PREFETCH(pf, y3 + ido, 1);
        const WideVec x0r = YLOAD2(x0, x0 + 4 * ido);
        const WideVec x0i = YLOAD2(x0 + 1, x0 + 4 * ido + 1);
        const WideVec x1r = YLOAD2(x0 + ido, x3 + 2 * ido);
        const WideVec x1i = YLOAD2(x0 + ido + 1, x3 + 2 * ido + 1);
        const WideVec x2r = YLOAD2(x0 + 2 * ido, x6);
        const WideVec x2i = YLOAD2(x0 + 2 * ido + 1, x6 + 1);
        const WideVec x3r = YLOAD2(x3, x3 + 4 * ido);
        const WideVec x3i = YLOAD2(x3 + 1, x3 + 4 * ido + 1);
        /* as bfly */
        const WideVec tr1 = YSUB(x0r, x2r);
        const WideVec tr2 = YADD(x0r, x2r);
        const WideVec ti1 = YSUB(x0i, x2i);
        const WideVec ti2 = YADD(x0i, x2i);
        const WideVec tr4 = YSUB(x3i, x1i);
        const WideVec ti4 = YSUB(x1r, x3r);
        const WideVec tr3 = YADD(x1r, x3r);
        const WideVec ti3 = YADD(x1i, x3i);
        YSTORE2(y0, y0 + ido, YADD(tr2, tr3));
        YSTORE2(y0 + 1, y0 + ido + 1, YADD(ti2, ti3));
        WideVec cr2 = YSUB(tr2, tr3);
        WideVec ci2 = YSUB(ti2, ti3);
        WideVec cr1 = YADD_FSIGN(tr1, tr4);
        WideVec cr3 = YSUB_FSIGN(tr1, tr4);
        WideVec ci1 = YADD_FSIGN(ti1, ti4);
        WideVec ci3 = YSUB_FSIGN(ti1, ti4);
        WideVec wr  = YSET1(wa1 + i);
        WideVec wi  = YSET1(wa1 + i + 1);
        YCPLXMUL_FSIGN(cr1, ci1, wr, wi);
        YSTORE2(y1, y1 + ido, cr1);
        YSTORE2(y1 + 1, y1 + ido + 1, ci1);
        wr = YSET1(wa2 + i);
        wi = YSET1(wa2 + i + 1);
        YCPLXMUL_FSIGN(cr2, ci2, wr, wi);
        YSTORE2(y2, y2 + ido, cr2);
        YSTORE2(y2 + 1, y2 + ido + 1, ci2);
        wr = YSET1(wa3 + i);
        wi = YSET1(wa3 + i + 1);
        YCPLXMUL_FSIGN(cr3, ci3, wr, wi);
        YSTORE2(y3, y3 + ido, cr3);
        YSTORE2(y3 + 1, y3 + ido + 1, ci3);
        Y_KEEP(x0);
        Y_KEEP(x3);
        Y_KEEP(x6);
        Y_KEEP(y0);
        Y_KEEP(y1);
        Y_KEEP(y2);
        Y_KEEP(y3);
      }
    }
  }

  /* Cplx4::body for ido == 2 (no twiddles): each element as [re | im] in one
     register (see L::wide), e of them per step: 2 with PF_LINES, so that each
     output stream gets a whole 64-byte line, its two halves stored one after
     the other, as steps() stores its four vectors. */
  static ALWAYS_INLINE(void) ri2(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                 const Scalar fsign, const int pf, const int e)
  {
    const int l1ido = 2 * l1;
    if (e == 2) {
      for (int k = 0; k < l1ido; k += 4, ch += 4, cc += 16) {
        WideVec y0, y1, y2, y3, z0, z1, z2, z3;
        PF_PREFETCH(pf, ch, 1);
        PF_PREFETCH(pf, ch + 1 * l1ido, 1);
        PF_PREFETCH(pf, ch + 2 * l1ido, 1);
        PF_PREFETCH(pf, ch + 3 * l1ido, 1);
        YPASSF4_RI(cc, y0, y1, y2, y3);
        YPASSF4_RI(cc + 8, z0, z1, z2, z3);
        YSTORE(ch, y0);
        YSTORE(ch + 2, z0);
        YSTORE(ch + l1ido, y1);
        YSTORE(ch + l1ido + 2, z1);
        YSTORE(ch + 2 * l1ido, y2);
        YSTORE(ch + 2 * l1ido + 2, z2);
        YSTORE(ch + 3 * l1ido, y3);
        YSTORE(ch + 3 * l1ido + 2, z3);
      }
      return;
    }
    for (int k = 0; k < l1ido; k += 2 * e, ch += 2 * e, cc += 8 * e) {
      PF_PREFETCH(pf, ch, 1);
      PF_PREFETCH(pf, ch + 1 * l1ido, 1);
      PF_PREFETCH(pf, ch + 2 * l1ido, 1);
      PF_PREFETCH(pf, ch + 3 * l1ido, 1);
      for (int s = 0; s < e; ++s) {
        const Scalar* c  = (const Scalar*) (cc + 8 * s);
        Scalar*       d  = (Scalar*) (ch + 2 * s);
        WideVec       c0 = YLOAD(c), c1 = YLOAD(c + 8), c2 = YLOAD(c + 16), c3 = YLOAD(c + 24);
        WideVec       t1 = YSUB(c0, c2), t2 = YADD(c0, c2), t3 = YADD(c1, c3), t4 = YMULI4(c1, c3);
        YSTORE(d, YADD(t2, t3));
        YSTORE(d + 4 * l1ido, YADD_FSIGN(t1, t4));
        YSTORE(d + 8 * l1ido, YSUB(t2, t3));
        YSTORE(d + 12 * l1ido, YSUB_FSIGN(t1, t4));
      }
    }
  }

  static ALWAYS_INLINE(void) body(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar fsign, const int pf)
  {
    /* fsign == -1 for forward transform and +1 for backward transform */
    if constexpr (L::wide) {
      if (pf & PF_RI4) {
        assert(ido == 2);
        if ((pf & PF_LINES) && l1 % 2 == 0) ri2(l1, cc, ch, fsign, pf, 2);
        else ri2(l1, cc, ch, fsign, pf, 1);
        return;
      }
      if ((pf & PF_ROWS) && ido > 2 && l1 % 2 == 0) {
        rows2(ido, l1, cc, ch, wa1, wa2, wa3, fsign, pf);
        return;
      }
    }
    if ((pf & PF_LINES) && sizeof(Vec) == 16 && (ido == 2 ? l1 % 2 == 0 : ido % 4 == 0))
      steps(ido, l1, cc, ch, wa1, wa2, wa3, fsign, pf, 2);
    else steps(ido, l1, cc, ch, wa1, wa2, wa3, fsign, pf, 1);
  }

  /* The loop of passb4_il: body with ido == 2, fsign == +1 and the outputs
     interleaved, e elements per step: 1, or 2 with whole-line stores (with
     PF_LINES and 16-byte vectors), so that each output stream gets a whole
     64-byte line at a time, as steps() stores them */
  static ALWAYS_INLINE(void) body_il(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, const int pf,
                                     const int e)
  {
    const Scalar fsign = +1;
    const int    l1ido = 2 * l1;
    if constexpr (L::wide) {
      if (pf & PF_RI4) {
        /* ri2() with the outputs interleaved */
        const typename Ops::Wide::Index il = YIL_IDX;
        if (e == 2) {
          for (int k = 0; k < l1ido; k += 4, ch += 4, cc += 16) {
            WideVec y0, y1, y2, y3, z0, z1, z2, z3;
            PF_PREFETCH(pf, ch, 1);
            PF_PREFETCH(pf, ch + 1 * l1ido, 1);
            PF_PREFETCH(pf, ch + 2 * l1ido, 1);
            PF_PREFETCH(pf, ch + 3 * l1ido, 1);
            YPASSF4_RI(cc, y0, y1, y2, y3);
            YPASSF4_RI(cc + 8, z0, z1, z2, z3);
            YSTORE(ch, YIL(y0, il));
            YSTORE(ch + 2, YIL(z0, il));
            YSTORE(ch + l1ido, YIL(y1, il));
            YSTORE(ch + l1ido + 2, YIL(z1, il));
            YSTORE(ch + 2 * l1ido, YIL(y2, il));
            YSTORE(ch + 2 * l1ido + 2, YIL(z2, il));
            YSTORE(ch + 3 * l1ido, YIL(y3, il));
            YSTORE(ch + 3 * l1ido + 2, YIL(z3, il));
          }
          return;
        }
        for (int k = 0; k < l1ido; k += 2 * e, ch += 2 * e, cc += 8 * e) {
          PF_PREFETCH(pf, ch, 1);
          PF_PREFETCH(pf, ch + 1 * l1ido, 1);
          PF_PREFETCH(pf, ch + 2 * l1ido, 1);
          PF_PREFETCH(pf, ch + 3 * l1ido, 1);
          for (int s = 0; s < e; ++s) {
            const Vec*    c  = cc + 8 * s;
            const WideVec c0 = YLOAD(c), c1 = YLOAD(c + 2), c2 = YLOAD(c + 4), c3 = YLOAD(c + 6);
            const WideVec t1 = YSUB(c0, c2), t2 = YADD(c0, c2), t3 = YADD(c1, c3),
                          t4 = YMULI4(c1, c3);
            YSTORE(ch + 2 * s, YIL(YADD(t2, t3), il));
            YSTORE(ch + 2 * s + l1ido, YIL(YADD_FSIGN(t1, t4), il));
            YSTORE(ch + 2 * s + 2 * l1ido, YIL(YSUB(t2, t3), il));
            YSTORE(ch + 2 * s + 3 * l1ido, YIL(YSUB_FSIGN(t1, t4), il));
          }
        }
        return;
      }
    }
    Reg o[8], q[8];
    for (int k = 0; k < l1ido; k += 2 * e, ch += 2 * e, cc += 8 * e) {
      PF_PREFETCH(pf, ch, 1);
      PF_PREFETCH(pf, ch + 1 * l1ido, 1);
      PF_PREFETCH(pf, ch + 2 * l1ido, 1);
      PF_PREFETCH(pf, ch + 3 * l1ido, 1);
      bfly2(cc, fsign, o, 2);
      if (e == 1) {
        for (int j = 0; j < 4; ++j) {
          const Reg re = o[2 * j], im = o[2 * j + 1];
          INTERLEAVE2(re, im, ch[j * l1ido], ch[j * l1ido + 1]);
        }
        continue;
      }
      bfly2(cc + 8, fsign, q, 2);
      for (int j = 0; j < 4; ++j) {
        Reg a0, a1, a2, a3;
        INTERLEAVE2(o[2 * j], o[2 * j + 1], a0, a1);
        INTERLEAVE2(q[2 * j], q[2 * j + 1], a2, a3);
        ch[j * l1ido]     = a0;
        ch[j * l1ido + 1] = a1;
        ch[j * l1ido + 2] = a2;
        ch[j * l1ido + 3] = a3;
      }
    }
  }

  template <int F>
  static NEVER_INLINE(void) passf4(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   Scalar fsign)
  {
    if (fsign < 0) {
      body(ido, l1, cc, ch, wa1, wa2, wa3, -1, F);
    } else {
      body(ido, l1, cc, ch, wa1, wa2, wa3, +1, F);
    }
  }

  /* The last pass of the backward complex transform (ido == 1, radix 8, 6
     or 4, as factorize_complex puts them last) with its output interleaved, for
     cfftb_il_ps: the INTERLEAVE2 sweep after the transform, fused with the
     pass. The same butterflies, so the same bits. pf as for call(); the
     loops are all in this one kernel. */
  static NEVER_INLINE(void) passb4_il(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, int pf)
  {
    /* two elements per step (the last argument) for whole-line stores */
    if constexpr (L::wide) {
      if (pf & PF_RI4) {
        if ((pf & PF_LINES) && l1 % 2 == 0) call_il<PF_RI4>(pf, l1, cc, ch, 2);
        else call_il<PF_RI4>(pf, l1, cc, ch, 1);
        return;
      }
    }
    if (L::whole_lines && (pf & PF_LINES) && sizeof(Vec) == 16 && l1 % 2 == 0)
      call_il<0>(pf, l1, cc, ch, 2);
    else call_il<0>(pf, l1, cc, ch, 1);
  }

  /* The kernel for the pass:
     - the [re | im] kernel, if ido == 2 and pf has PF_RI4;
     - else the row kernel, if pf has PF_ROWS without PF_LINES and the pass
       has two blocks to pair (ido > 2, l1 even);
     - else the ordinary loop, on the vectors of the layout (L::Vec).
     The first two exist only in a layout with L::wide. Any other layout,
     whatever its number of lanes, always takes the ordinary loop.
     The kernel stores whole lines if pf has PF_LINES (the row kernel never
     does), and it prefetches if pf has PF_ALL. Both need a layout that
     has them (L::whole_lines, L::prefetch). */
  static ALWAYS_INLINE(void) call(int pf, int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  Scalar fsign)
  {
    if constexpr (L::wide) {
      if (ido == 2 && (pf & PF_RI4)) {
        call_ln<PF_RI4>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
      } else if ((pf & (PF_ROWS | PF_LINES)) == PF_ROWS && ido > 2 && l1 % 2 == 0) {
        call_pf<PF_ROWS>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
      } else {
        call_ln<0>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
      }
    } else {
      call_ln<0>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
    }
  }

private:
  /* passf4<Base | PF_ALL> if pf has PF_ALL and the layout prefetches,
     else passf4<Base> */
  template <int Base>
  static ALWAYS_INLINE(void) call_pf([[maybe_unused]] int pf, int ido, int l1,
                                     const Vec* RESTRICT cc, Vec* RESTRICT ch, const Scalar* wa1,
                                     const Scalar* wa2, const Scalar* wa3, Scalar fsign)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) passf4<Base | PF_ALL>(ido, l1, cc, ch, wa1, wa2, wa3, fsign);
      else passf4<Base>(ido, l1, cc, ch, wa1, wa2, wa3, fsign);
    } else {
      passf4<Base>(ido, l1, cc, ch, wa1, wa2, wa3, fsign);
    }
  }
  /* call_pf<Base | PF_LINES> if pf has PF_LINES and the layout stores
     whole lines, else call_pf<Base> */
  template <int Base>
  static ALWAYS_INLINE(void) call_ln(int pf, int ido, int l1, const Vec* RESTRICT cc,
                                     Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2,
                                     const Scalar* wa3, Scalar fsign)
  {
    if constexpr (L::whole_lines) {
      if (pf & PF_LINES) call_pf<Base | PF_LINES>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
      else call_pf<Base>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
    } else {
      call_pf<Base>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
    }
  }
  /* body_il with the flags Base, and PF_ALL if pf has it and the layout
     prefetches */
  template <int Base>
  static ALWAYS_INLINE(void) call_il([[maybe_unused]] int pf, int l1, const Vec* RESTRICT cc,
                                     Vec* RESTRICT ch, const int e)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) body_il(l1, cc, ch, Base | PF_ALL, e);
      else body_il(l1, cc, ch, Base, e);
    } else {
      body_il(l1, cc, ch, Base, e);
    }
  }
};
/* the kernels, instantiated here as those of Cplx3 */
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<0>;
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL>;
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_LINES>;
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL | PF_LINES>;
/* the row kernels (PF_ROWS), with and without the prefetches */
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ROWS>;
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL | PF_ROWS>;
/* the [re | im] kernel of the last pass (PF_RI4; ido == 2), with and
   without the prefetches and whole-line stores */
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_RI4>;
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL | PF_RI4>;
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_LINES | PF_RI4>;
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL | PF_LINES | PF_RI4>;
} /* namespace */

namespace {
/*
  The complex radix-5 pass, forward (fsign = -1) and backward (+1), a
  template of the layout L, as Cplx3: body is its loop, passf5 the
  out-of-line kernel, which inlines body with the sign as a constant. There
  is only that one, so a pass calls it directly.

  No prefetches here: with them, single-precision complex lengths with
  radix-5 passes were up to 2.6% slower on a Xeon 6975P-C, about as much as
  double precision gained there.

  ido == 2 as for Cplx3::body
*/
template <class L> struct Cplx5
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;
  /* the type of the kernel */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1, const Scalar* wa2,
                      const Scalar* wa3, const Scalar* wa4, Scalar fsign);

  /* the radix-5 butterfly of Cplx5::body and SplitTop::bfly5 for one element: its inputs
     c[j*s], c[j*s + 1] (j = 0..4), its twiddles w1..w4 (re, im); output j to d[j*ds],
     d[j*ds + 1]. c and d are not RESTRICT: with it, GCC for arm64 makes the loop of
     SplitTop::body a sixth longer in double precision. */
  static ALWAYS_INLINE(void) bfly(const Vec* c, int s, const Scalar* w1, const Scalar* w2,
                                  const Scalar* w3, const Scalar* w4, const Scalar fsign, Vec* d,
                                  int ds)
  {
    static const Scalar tr11 = (Scalar) 0.30901699437494742410; /* cos(2*pi/5) = (sqrt(5)-1)/4 */
    const Scalar        ti11 = (Scalar) 0.95105651629515357212 * fsign; /* sin(2*pi/5) */
    static const Scalar tr12 = (Scalar) -0.80901699437494742410; /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
    const Scalar        ti12 = (Scalar) 0.58778525229247312917 * fsign; /* sin(4*pi/5) */
    const Reg           ti4  = VSUB(c[s + 1], c[4 * s + 1]);
    const Reg           ti1  = VADD(c[s + 1], c[4 * s + 1]);
    const Reg           ti3  = VSUB(c[2 * s + 1], c[3 * s + 1]);
    const Reg           ti2  = VADD(c[2 * s + 1], c[3 * s + 1]);
    const Reg           tr4  = VSUB(c[s], c[4 * s]);
    const Reg           tr1  = VADD(c[s], c[4 * s]);
    const Reg           tr3  = VSUB(c[2 * s], c[3 * s]);
    const Reg           tr2  = VADD(c[2 * s], c[3 * s]);
    d[0]                     = VADD(c[0], VADD(tr1, tr2));
    d[1]                     = VADD(c[1], VADD(ti1, ti2));
    const Reg    cr1         = VADD(c[0], SVMADD(tr11, tr1, SVMUL(tr12, tr2)));
    const Reg    ci1         = VADD(c[1], SVMADD(tr11, ti1, SVMUL(tr12, ti2)));
    const Reg    cr2         = VADD(c[0], SVMADD(tr12, tr1, SVMUL(tr11, tr2)));
    const Reg    ci2         = VADD(c[1], SVMADD(tr12, ti1, SVMUL(tr11, ti2)));
    const Reg    cr4         = SVMADD(ti11, tr4, SVMUL(ti12, tr3));
    const Reg    ci4         = SVMADD(ti11, ti4, SVMUL(ti12, ti3));
    const Reg    cr3         = SVMSUB(ti11, tr3, SVMUL(ti12, tr4));
    const Reg    ci3         = SVMSUB(ti11, ti3, SVMUL(ti12, ti4));
    Reg          dr2         = VSUB(cr2, ci3);
    Reg          dr3         = VADD(cr2, ci3);
    Reg          di2         = VADD(ci2, cr3);
    Reg          di3         = VSUB(ci2, cr3);
    Reg          dr4         = VADD(cr1, ci4);
    Reg          dr1         = VSUB(cr1, ci4);
    Reg          di4         = VSUB(ci1, cr4);
    Reg          di1         = VADD(ci1, cr4);
    const Scalar wr1 = w1[0], wi1 = fsign * w1[1];
    const Scalar wr2 = w2[0], wi2 = fsign * w2[1];
    const Scalar wr3 = w3[0], wi3 = fsign * w3[1];
    const Scalar wr4 = w4[0], wi4 = fsign * w4[1];
    VCPLXMUL(dr1, di1, LD_PS1(wr1), LD_PS1(wi1));
    d[ds]     = dr1;
    d[ds + 1] = di1;
    VCPLXMUL(dr2, di2, LD_PS1(wr2), LD_PS1(wi2));
    d[2 * ds]     = dr2;
    d[2 * ds + 1] = di2;
    VCPLXMUL(dr3, di3, LD_PS1(wr3), LD_PS1(wi3));
    d[3 * ds]     = dr3;
    d[3 * ds + 1] = di3;
    VCPLXMUL(dr4, di4, LD_PS1(wr4), LD_PS1(wi4));
    d[4 * ds]     = dr4;
    d[4 * ds + 1] = di4;
  }

  static ALWAYS_INLINE(void) body(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar* wa4, const Scalar fsign)
  {
    const int l1ido = l1 * ido;
    assert(ido >= 2);
    for (int k = 0; k < l1ido; k += ido, cc += 5 * ido, ch += ido) {
      for (int i = 0; i < ido - 1; i += 2) {
        bfly(cc + i, ido, wa1 + i, wa2 + i, wa3 + i, wa4 + i, fsign, ch + i, l1ido);
      }
    }
  }

  static NEVER_INLINE(void) passf5(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar* wa4, Scalar fsign)
  {
    if (fsign < 0) {
      body(ido, l1, cc, ch, wa1, wa2, wa3, wa4, -1);
    } else {
      body(ido, l1, cc, ch, wa1, wa2, wa3, wa4, +1);
    }
  }
};
/* instantiated here for its place in the object (see pffft_priv_impl.hpp) */
template Cplx5<SimdLayout>::Kernel Cplx5<SimdLayout>::passf5;
} /* namespace */

#undef YPASSF4_RI
