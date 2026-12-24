/* Part of pffft_priv_impl.h: the kernels of the passes, as templates of the
   layout, formatted with clang-format (.clang-format).

   Not a header of its own: pffft_priv_impl.h includes it once, after the
   macros and types that it uses. The line that instantiates a kernel, not
   its template, decides its place among the functions of the copy, on which
   GCC's folding and cloning of them depend: some kernels are instantiated
   here, the others further down in pffft_priv_impl.h, and those with eight
   lanes after all of them. */

/* the layouts of this copy as C++ types, for the kernels that are
   templates of them */
#include "pffft_layout.hpp"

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
        ch[0]         = VADD(cc[0], cc[ido + 0]);
        ch[l1ido]     = VSUB(cc[0], cc[ido + 0]);
        ch[1]         = VADD(cc[1], cc[ido + 1]);
        ch[l1ido + 1] = VSUB(cc[1], cc[ido + 1]);
      }
    } else {
      for (int k = 0; k < l1ido; k += ido, ch += ido, cc += 2 * ido) {
        for (int i = 0; i < ido - 1; i += 2) {
          Reg       tr2 = VSUB(cc[i + 0], cc[i + ido + 0]);
          Reg       ti2 = VSUB(cc[i + 1], cc[i + ido + 1]);
          const Reg wr  = LD_PS1(wa1[i]);
          const Reg wi  = VMUL(LD_PS1(fsign), LD_PS1(wa1[i + 1]));
          ch[i]         = VADD(cc[i + 0], cc[i + ido + 0]);
          ch[i + 1]     = VADD(cc[i + 1], cc[i + ido + 1]);
          VCPLXMUL(tr2, ti2, wr, wi);
          ch[i + l1ido]     = tr2;
          ch[i + l1ido + 1] = ti2;
        }
      }
    }
  }
};
/* instantiated here for its place in the object (see the top of this file) */
template Cplx2<SimdLayout>::Kernel Cplx2<SimdLayout>::passf2;
} /* namespace */

/*
  passf3 and passb3 has been merged here (Cplx3), fsign = -1 for passf3, +1 for passb3

  The radix-3/5 twiddle constants are written as full-precision double literals
  without an 'f' suffix, for the copies whose Scalar is double. In single
  precision the values round to the same floats as literals with the suffix.

  ido == 2 (one complex vector per leg) is the last pass of a complex
  transform whose Ncvec has no factor 4, which is only possible with
  one lane (cffti1_ps). The loop then runs once per k, with the
  twiddles 1 and 0 that cffti1_ps writes for the first element of each leg.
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

  static ALWAYS_INLINE(void) body(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar fsign,
                                  const int pf)
  {
    static const Scalar taur = (Scalar) -0.5;                    /* cos(2*pi/3)   */
    const Scalar taui = (Scalar) 0.86602540378443864676 * fsign; /* sin(2*pi/3) = sqrt(3)/2 */
    /* the temporaries of PASSF3_BFLY: here, not in the loop, where GCC
       picks another loop test for armhf */
    Reg       tr2, ti2, cr2, ci2, cr3, ci3, dr2, di2, dr3, di3;
    const int l1ido = l1 * ido;
    Scalar    wr1, wi1, wr2, wi2;
    assert(ido >= 2);
    for (int k = 0; k < l1ido; k += ido, cc += 3 * ido, ch += ido) {
      for (int i = 0; i < ido - 1; i += 2) {
        PF_PREFETCH(pf, ch + i, 1);
        PF_PREFETCH(pf, ch + i + l1ido, 1);
        PF_PREFETCH(pf, ch + i + 2 * l1ido, 1);
        PASSF3_BFLY(cc[i], cc[i + 1], cc[i + ido], cc[i + ido + 1], cc[i + 2 * ido],
                    cc[i + 2 * ido + 1], wa1, wa2, i, ch[i], ch[i + 1], ch[i + l1ido],
                    ch[i + l1ido + 1], ch[i + 2 * l1ido], ch[i + 2 * l1ido + 1]);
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
   instances made at the end of the file, gcc folds and clones them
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
    Reg cr3 = VSUB(tr2, tr3);
    d[1]    = VADD(ti2, ti3);
    Reg ci3 = VSUB(ti2, ti3);

    Reg          cr2 = VADD_FSIGN(tr1, tr4);
    Reg          cr4 = VSUB_FSIGN(tr1, tr4);
    Reg          ci2 = VADD_FSIGN(ti1, ti4);
    Reg          ci4 = VSUB_FSIGN(ti1, ti4);
    const Scalar wr1 = w1[0];
    const Scalar wi1 = fsign * w1[1];
    VCPLXMUL(cr2, ci2, LD_PS1(wr1), LD_PS1(wi1));
    const Scalar wr2 = w2[0];
    const Scalar wi2 = fsign * w2[1];
    d[ds]            = cr2;
    d[ds + 1]        = ci2;

    VCPLXMUL(cr3, ci3, LD_PS1(wr2), LD_PS1(wi2));
    const Scalar wr3 = w3[0];
    const Scalar wi3 = fsign * w3[1];
    d[2 * ds]        = cr3;
    d[2 * ds + 1]    = ci3;

    VCPLXMUL(cr4, ci4, LD_PS1(wr3), LD_PS1(wi3));
    d[3 * ds]     = cr4;
    d[3 * ds + 1] = ci4;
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

  /* Cplx4::body for ido > 2 and an even l1: rows k and k+1 in each register
     (see L::wide). Input j of element i/2 of row k is cc[i + j*ido], of row
     k+1 cc[i + (j+4)*ido]; output j goes to ch[i + j*l1ido], of row k+1 to
     ch[i + j*l1ido + ido]. Three input and four output pointers, stepped
     together, keep the sixteen streams in registers with gcc and MSVC. */
  static ALWAYS_INLINE(void) rows2(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                   const Scalar fsign, const int pf)
  {
    const int l1ido = l1 * ido;
    for (int k = 0; k < l1ido; k += 2 * ido, ch += 2 * ido, cc += 8 * ido) {
      /* block m = 0..7 (input j of row k, then of row k+1) at cc + m*ido */
      const Vec* b0 = cc;
      const Vec* b3 = cc + 3 * ido;
      const Vec* b6 = cc + 6 * ido;
      Vec*       o0 = ch;
      Vec*       o1 = ch + l1ido;
      Vec*       o2 = ch + 2 * l1ido;
      Vec*       o3 = ch + 3 * l1ido;
      for (int i  = 0; i < ido - 1;
           i += 2, b0 += 2, b3 += 2, b6 += 2, o0 += 2, o1 += 2, o2 += 2, o3 += 2)
      {
        PF_PREFETCH(pf, o0, 1);
        PF_PREFETCH(pf, o0 + ido, 1);
        PF_PREFETCH(pf, o1, 1);
        PF_PREFETCH(pf, o1 + ido, 1);
        PF_PREFETCH(pf, o2, 1);
        PF_PREFETCH(pf, o2 + ido, 1);
        PF_PREFETCH(pf, o3, 1);
        PF_PREFETCH(pf, o3 + ido, 1);
        const WideVec x0r = YLOAD2(b0, b0 + 4 * ido);
        const WideVec x0i = YLOAD2(b0 + 1, b0 + 4 * ido + 1);
        const WideVec x1r = YLOAD2(b0 + ido, b3 + 2 * ido);
        const WideVec x1i = YLOAD2(b0 + ido + 1, b3 + 2 * ido + 1);
        const WideVec x2r = YLOAD2(b0 + 2 * ido, b6);
        const WideVec x2i = YLOAD2(b0 + 2 * ido + 1, b6 + 1);
        const WideVec x3r = YLOAD2(b3, b3 + 4 * ido);
        const WideVec x3i = YLOAD2(b3 + 1, b3 + 4 * ido + 1);
        /* as bfly */
        const WideVec tr1 = YSUB(x0r, x2r);
        const WideVec tr2 = YADD(x0r, x2r);
        const WideVec ti1 = YSUB(x0i, x2i);
        const WideVec ti2 = YADD(x0i, x2i);
        const WideVec tr4 = YSUB(x3i, x1i);
        const WideVec ti4 = YSUB(x1r, x3r);
        const WideVec tr3 = YADD(x1r, x3r);
        const WideVec ti3 = YADD(x1i, x3i);
        YSTORE2(o0, o0 + ido, YADD(tr2, tr3));
        YSTORE2(o0 + 1, o0 + ido + 1, YADD(ti2, ti3));
        WideVec cr3 = YSUB(tr2, tr3);
        WideVec ci3 = YSUB(ti2, ti3);
        WideVec cr2 = YADD_FSIGN(tr1, tr4);
        WideVec cr4 = YSUB_FSIGN(tr1, tr4);
        WideVec ci2 = YADD_FSIGN(ti1, ti4);
        WideVec ci4 = YSUB_FSIGN(ti1, ti4);
        WideVec wr  = YSET1(wa1 + i);
        WideVec wi  = YSET1(wa1 + i + 1);
        YCPLXMUL_FSIGN(cr2, ci2, wr, wi);
        YSTORE2(o1, o1 + ido, cr2);
        YSTORE2(o1 + 1, o1 + ido + 1, ci2);
        wr = YSET1(wa2 + i);
        wi = YSET1(wa2 + i + 1);
        YCPLXMUL_FSIGN(cr3, ci3, wr, wi);
        YSTORE2(o2, o2 + ido, cr3);
        YSTORE2(o2 + 1, o2 + ido + 1, ci3);
        wr = YSET1(wa3 + i);
        wi = YSET1(wa3 + i + 1);
        YCPLXMUL_FSIGN(cr4, ci4, wr, wi);
        YSTORE2(o3, o3 + ido, cr4);
        YSTORE2(o3 + 1, o3 + ido + 1, ci4);
        Y_KEEP(b0);
        Y_KEEP(b3);
        Y_KEEP(b6);
        Y_KEEP(o0);
        Y_KEEP(o1);
        Y_KEEP(o2);
        Y_KEEP(o3);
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
     or 4, as cffti1_ps puts them last) with its output interleaved, for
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
       has two rows to pair (ido > 2, l1 even);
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

  static ALWAYS_INLINE(void) body(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar* wa4, const Scalar fsign)
  {
    static const Scalar tr11 = (Scalar) 0.30901699437494742410; /* cos(2*pi/5) = (sqrt(5)-1)/4 */
    const Scalar        ti11 = (Scalar) 0.95105651629515357212 * fsign; /* sin(2*pi/5) */
    static const Scalar tr12 = (Scalar) -0.80901699437494742410; /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
    const Scalar        ti12 = (Scalar) 0.58778525229247312917 * fsign; /* sin(4*pi/5) */
    /* the temporaries of PASSF5_BFLY */
    Reg ci2, ci3, ci4, ci5, di3, di4, di5, di2, cr2, cr3, cr5, cr4, ti2, ti3, ti4, ti5, dr3, dr4,
        dr5, dr2, tr2, tr3, tr4, tr5;
    Scalar wr1, wi1, wr2, wi2, wr3, wi3, wr4, wi4;

    /* indexed by macros, l1 * ido not taken out of the loop: written as in Cplx3,
       Apple's Clang compiles it to other code */
#define cc_ref(a_1, a_2) cc[(a_2 - 1) * ido + a_1 + 1]
#define ch_ref(a_1, a_3) ch[(a_3 - 1) * l1 * ido + a_1 + 1]
    assert(ido >= 2);
    for (int k = 0; k < l1; ++k, cc += 5 * ido, ch += ido) {
      for (int i = 0; i < ido - 1; i += 2) {
        PASSF5_BFLY(cc_ref(i - 1, 1), cc_ref(i, 1), cc_ref(i - 1, 2), cc_ref(i, 2),
                    cc_ref(i - 1, 3), cc_ref(i, 3), cc_ref(i - 1, 4), cc_ref(i, 4),
                    cc_ref(i - 1, 5), cc_ref(i, 5), wa1, wa2, wa3, wa4, i, ch_ref(i - 1, 1),
                    ch_ref(i, 1), ch_ref(i - 1, 2), ch_ref(i, 2), ch_ref(i - 1, 3), ch_ref(i, 3),
                    ch_ref(i - 1, 4), ch_ref(i, 4), ch_ref(i - 1, 5), ch_ref(i, 5));
      }
    }
#undef ch_ref
#undef cc_ref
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
/* instantiated here for its place in the object (see the top of this file) */
template Cplx5<SimdLayout>::Kernel Cplx5<SimdLayout>::passf5;
} /* namespace */

/* Store output j of a last pass (ido == 1): the vector re of real and the
   vector im of imaginary parts as two vectors, or, if the loop's template
   argument Interleaved is true, interleaved, as the INTERLEAVE2 sweep after
   the backward complex transform makes them (for cfftb_il_ps). YPASS_ST: the
   same of an output [re | im] (L::wide). Macros, so that re is stored before
   im is computed: with a function, which gets both, the compilers make other
   code of the loops. */
#define PASS_ST(j, re, im)                                         \
  do {                                                             \
    if constexpr (Interleaved) {                                   \
      const Reg re_ = re, im_ = im;                                \
      INTERLEAVE2(re_, im_, ch[j * l1ido + 0], ch[j * l1ido + 1]); \
    } else {                                                       \
      ch[j * l1ido + 0] = re;                                      \
      ch[j * l1ido + 1] = im;                                      \
    }                                                              \
  } while (0)
#define YPASS_ST(j, X)                                                  \
  do {                                                                  \
    if constexpr (Interleaved) YSTORE(ch + j * l1ido, YIL(X, YIL_IDX)); \
    else YSTORE(ch + j * l1ido, X);                                     \
  } while (0)

/*
  passf8 and passb8 merged here, fsign = -1 for passf8, +1 for passb8

  Radix-8 DFT via two radix-4 DFTs:
    even outputs from DFT-4 of (x0+x4, x1+x5, x2+x6, x3+x7)
    odd  outputs from DFT-4 of (x0-x4, x1-x5, x2-x6, x3-x7)*W8^k

  cffti1_ps puts a factor 8 only last, where its ido is 1 and so the ido
  passed here (idot of cfftf1_ps) is 2: each leg is one complex vector
  and the twiddles are all 1, as in the ido == 2 branch of Cplx4. So
  this pass takes no twiddles, and the strides are constants.
*/
/* The radix-8 [re | im] loop writes 8 output streams l1ido vectors apart.
   Where that is a multiple of the size of one way of the L1 data cache
   (Y_RI8_ALIASED), the 8 lines it writes in a step fall into one set, and
   with the line it reads they are more than the 8 ways of the L1 of AMD
   Zen 3 and Zen 4 hold. Against the four-lane loop there, the transforms
   whose last pass this is (N = 8192, 32768, 40960, 131072, 163840, 524288,
   655360, 2097152, 2621440) were 1.5 to 5% slower on an EPYC 9V74 (Zen 4)
   with gcc, clang, MSVC and clang-cl, and an EPYC 7763 (Zen 3) gained
   nothing, where both gained 4 to 7% at the other lengths (2048, 10240,
   12800, 16000); CPUs whose L1 has 12 ways (EPYC 9V45, Xeon 6975P-C and
   8573C) gained 1 to 8% at both. Storing each output as two 128-bit halves
   won it back on the 9V74, but cost 2 to 3 points at the other lengths and
   1 to 2 points on the 9V45 at these. So at these strides the loop
   prefetches each output line for writing one line ahead: against the
   four-lane loop the 9V74 then -1.5 to +0.4% (gcc, clang, clang-cl),
   the 7763 +0.5 to +1.6%, the 9V45 and 6975P-C as without, the 8573C up to
   2 points more. PFFFT_DISABLE_PREFETCH leaves these prefetches out too; a
   build that targets Zen keeps them (PF_NO_PREFETCH is about the output
   prefetches of the other passes, and Zen 4 is where these pay). */
#ifndef PFFFT_DISABLE_PREFETCH
#  define Y_RI8_ALIASED(l1ido) ((size_t) (l1ido) * sizeof(Vec) % Ops::Wide::l1_way_bytes == 0)
#endif
/* the prefetches of the 8 output streams; written out: MSVC does not unroll
   a loop of these. A macro: with a function, Clang makes other code of the
   loops */
#define PF_PREFETCH8                    \
  do {                                  \
    PF_PREFETCH(pf, ch, 1);             \
    PF_PREFETCH(pf, ch + 1 * l1ido, 1); \
    PF_PREFETCH(pf, ch + 2 * l1ido, 1); \
    PF_PREFETCH(pf, ch + 3 * l1ido, 1); \
    PF_PREFETCH(pf, ch + 4 * l1ido, 1); \
    PF_PREFETCH(pf, ch + 5 * l1ido, 1); \
    PF_PREFETCH(pf, ch + 6 * l1ido, 1); \
    PF_PREFETCH(pf, ch + 7 * l1ido, 1); \
  } while (0)
namespace {
/*
  The complex radix-8 pass (above), a template of the layout L, as Cplx3:
  body is its loop, passf8<F> the out-of-line kernels with the flags F, and
  call() picks one. fsign goes to body as a constant: VADD_FSIGN and
  VSUB_FSIGN are then one VADD or VSUB, and each multiply by W8^1 or W8^3
  takes 2 vector multiplies instead of 4. body<true> stores the outputs
  interleaved (PASS_ST), for passb8_il.
*/
template <class L> struct Cplx8
{
  using Ops     = typename L::Ops;
  using Vec     = typename L::Vec;
  using Reg     = typename L::Reg;
  using Scalar  = typename L::Scalar;
  using WideVec = typename L::WideVec;
  /* the types of the kernels passf8<F>, and of passb8_il */
  using Kernel   = void(int ido, int l1, const Vec* cc, Vec* ch, Scalar fsign);
  using KernelIl = void(int l1, const Vec* cc, Vec* ch, int pf);

  /* With eight lanes (whose backends have FMA) the K8 products are fused
     into the additions of Step 4, as in DFT8_FWD: one rounding fewer per odd
     output, which keeps double precision as accurate as four lanes at the
     powers of 4, where eight lanes take a radix-8 pass and four lanes none. */
  static constexpr bool fused = L::lanes == 8;
  template <bool Interleaved>
  static ALWAYS_INLINE(void) body(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar fsign, const int pf)
  {
    const int l1ido = 2 * l1;
    if constexpr (L::wide) {
      if (pf & PF_RI8) {
        /* here, not in a function of their own, where GCC makes other code of
           the loops */
#ifdef Y_RI8_ALIASED
        if (Y_RI8_ALIASED(l1ido)) {
          for (int k = 0; k < l1ido; k += 2, cc += 16, ch += 2) {
            PF_PREFETCH8;
            YPREFETCHW(ch + 4);
            YPREFETCHW(ch + 1 * l1ido + 4);
            YPREFETCHW(ch + 2 * l1ido + 4);
            YPREFETCHW(ch + 3 * l1ido + 4);
            YPREFETCHW(ch + 4 * l1ido + 4);
            YPREFETCHW(ch + 5 * l1ido + 4);
            YPREFETCHW(ch + 6 * l1ido + 4);
            YPREFETCHW(ch + 7 * l1ido + 4);
            bfly_ri<Interleaved>(cc, ch, l1ido, fsign);
          }
          return;
        }
#endif
        for (int k = 0; k < l1ido; k += 2, cc += 16, ch += 2) {
          PF_PREFETCH8;
          bfly_ri<Interleaved>(cc, ch, l1ido, fsign);
        }
        return;
      }
    }
    static const Scalar           K8  = (Scalar) M_SQRT1_2; /* cos(pi/4) = sin(pi/4) = 1/sqrt(2) */
    [[maybe_unused]] const Scalar nK8 = -K8;
    for (int k = 0; k < l1ido; k += 2, cc += 16, ch += 2) {
      PF_PREFETCH8;
      /* Load 8 inputs: cc[2*leg + 0] = real, cc[2*leg + 1] = imag */
      const Reg x0r = cc[0], x0i = cc[1];
      const Reg x1r = cc[2], x1i = cc[3];
      const Reg x2r = cc[4], x2i = cc[5];
      const Reg x3r = cc[6], x3i = cc[7];
      const Reg x4r = cc[8], x4i = cc[9];
      const Reg x5r = cc[10], x5i = cc[11];
      const Reg x6r = cc[12], x6i = cc[13];
      const Reg x7r = cc[14], x7i = cc[15];

      /* Step 1: sums and diffs at stride 4 */
      const Reg s0r = VADD(x0r, x4r), s0i = VADD(x0i, x4i);
      const Reg s1r = VADD(x1r, x5r), s1i = VADD(x1i, x5i);
      const Reg s2r = VADD(x2r, x6r), s2i = VADD(x2i, x6i);
      const Reg s3r = VADD(x3r, x7r), s3i = VADD(x3i, x7i);
      const Reg d0r = VSUB(x0r, x4r), d0i = VSUB(x0i, x4i);
      const Reg d1r = VSUB(x1r, x5r), d1i = VSUB(x1i, x5i);
      const Reg d2r = VSUB(x2r, x6r), d2i = VSUB(x2i, x6i);
      const Reg d3r = VSUB(x3r, x7r), d3i = VSUB(x3i, x7i);

      /* Step 2: twiddle diffs by W8^k */
      /* d0 *= W8^0 = 1 (no-op) */
      /* d1 *= W8^1 = K8*(1 + fsign*j) */
      /* d2 *= W8^2 = fsign*j: in Step 4 */
      /* d3 *= W8^3 = K8*(-1 + fsign*j) */
      Reg e1r, e1i, e3r, e3i;
      if constexpr (fused) { /* Step 4 multiplies */
        e1r = VSUB_FSIGN(d1r, d1i);
        e1i = VADD_FSIGN(d1i, d1r);
        e3r = VADD_FSIGN(d3r, d3i);
        e3i = VSUB_FSIGN(d3i, d3r);
      } else {
        e1r = VMUL(LD_PS1(K8), VSUB_FSIGN(d1r, d1i));
        e1i = VMUL(LD_PS1(K8), VADD_FSIGN(d1i, d1r));
        e3r = VMUL(LD_PS1(nK8), VADD_FSIGN(d3r, d3i));
        e3i = VMUL(LD_PS1(nK8), VSUB_FSIGN(d3i, d3r));
      }

      /* Step 3: DFT-4 on sums -> even outputs (0,2,4,6) */
      {
        const Reg t1r = VSUB(s0r, s2r), t1i = VSUB(s0i, s2i);
        const Reg t2r = VADD(s0r, s2r), t2i = VADD(s0i, s2i);
        const Reg t4i = VSUB(s1r, s3r); /* times fsign below */
        const Reg t4r = VSUB(s3i, s1i);
        const Reg t3r = VADD(s1r, s3r), t3i = VADD(s1i, s3i);

        PASS_ST(0, VADD(t2r, t3r), VADD(t2i, t3i));
        PASS_ST(2, VADD_FSIGN(t1r, t4r), VADD_FSIGN(t1i, t4i));
        PASS_ST(4, VSUB(t2r, t3r), VSUB(t2i, t3i));
        PASS_ST(6, VSUB_FSIGN(t1r, t4r), VSUB_FSIGN(t1i, t4i));
      }

      /* Step 4: DFT-4 on diffs -> odd outputs (1,3,5,7) */
      {
        /* d2 times fsign*j: d2r' = -fsign*d2i, d2i' = fsign*d2r */
        const Reg t1r = VADD_FSIGN(d0r, d2i), t1i = VSUB_FSIGN(d0i, d2r);
        const Reg t2r = VSUB_FSIGN(d0r, d2i), t2i = VADD_FSIGN(d0i, d2r);
        if constexpr (fused) {
          /* the K8 of e1 and the -K8 of e3, left out in Step 2 */
          const Reg k_ = LD_PS1(K8);
          const Reg er = VSUB(e1r, e3r), ei = VSUB(e1i, e3i); /* t3 = K8*e */
          const Reg ar = VADD(e1r, e3r), ai = VADD(e1i, e3i); /* t4 = K8*(-ai, ar) */
          PASS_ST(1, VMADD(er, k_, t2r), VMADD(ei, k_, t2i));
          PASS_ST(5, VMSUB(er, k_, t2r), VMSUB(ei, k_, t2i));
          if (fsign < 0) {
            PASS_ST(3, VMADD(ai, k_, t1r), VMSUB(ar, k_, t1i));
            PASS_ST(7, VMSUB(ai, k_, t1r), VMADD(ar, k_, t1i));
          } else {
            PASS_ST(3, VMSUB(ai, k_, t1r), VMADD(ar, k_, t1i));
            PASS_ST(7, VMADD(ai, k_, t1r), VMSUB(ar, k_, t1i));
          }
        } else {
          const Reg t4i = VSUB(e1r, e3r); /* times fsign below */
          const Reg t4r = VSUB(e3i, e1i);
          const Reg t3r = VADD(e1r, e3r), t3i = VADD(e1i, e3i);

          PASS_ST(1, VADD(t2r, t3r), VADD(t2i, t3i));
          PASS_ST(3, VADD_FSIGN(t1r, t4r), VADD_FSIGN(t1i, t4i));
          PASS_ST(5, VSUB(t2r, t3r), VSUB(t2i, t3i));
          PASS_ST(7, VSUB_FSIGN(t1r, t4r), VSUB_FSIGN(t1i, t4i));
        }
      }
    }
  }

  template <int F>
  static NEVER_INLINE(void) passf8([[maybe_unused]] int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, Scalar fsign)
  {
    assert(ido == 2);
    if (fsign < 0) {
      body<false>(l1, cc, ch, -1, F);
    } else {
      body<false>(l1, cc, ch, +1, F);
    }
  }

  /* the backward pass with its output interleaved, as Cplx4::passb4_il */
  static NEVER_INLINE(void) passb8_il(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, int pf)
  {
    if constexpr (L::wide) {
      if (pf & PF_RI8) {
        call_il<PF_RI8>(pf, l1, cc, ch);
        return;
      }
    }
    call_il<0>(pf, l1, cc, ch);
  }

  /* The kernel for the pass: the [re | im] kernel if the layout has it
     (L::wide) and pf has PF_RI8, else the ordinary loop, on the vectors of the
     layout (L::Vec). The kernel prefetches if the layout does (L::prefetch)
     and pf has PF_ALL. */
  static ALWAYS_INLINE(void) call(int pf, int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  Scalar fsign)
  {
    if constexpr (L::wide) {
      if (pf & PF_RI8) call_pf<PF_RI8>(pf, ido, l1, cc, ch, fsign);
      else call_pf<0>(pf, ido, l1, cc, ch, fsign);
    } else {
      call_pf<0>(pf, ido, l1, cc, ch, fsign);
    }
  }

private:
  /* one step of the [re | im] loops (see L::wide): each element in one
     register, the same operations per element. A pair of results with
     opposite signs, such as K8*(a + b) and K8*(b - a), takes one half of
     the sum and one of the difference of the element and its halves swapped
     (YLOHI). */
  template <bool Interleaved>
  static ALWAYS_INLINE(void) bfly_ri(const Vec* RESTRICT cc, Vec* RESTRICT ch, int l1ido,
                                     const Scalar fsign)
  {
    static const Scalar K8  = (Scalar) M_SQRT1_2;
    const WideVec       yK8 = YSPLAT(K8), ynK8 = YSPLAT(-K8);
    const WideVec       x0 = YLOAD(cc), x1 = YLOAD(cc + 2), x2 = YLOAD(cc + 4), x3 = YLOAD(cc + 6);
    const WideVec x4 = YLOAD(cc + 8), x5 = YLOAD(cc + 10), x6 = YLOAD(cc + 12), x7 = YLOAD(cc + 14);
    const WideVec s0 = YADD(x0, x4), s1 = YADD(x1, x5), s2 = YADD(x2, x6), s3 = YADD(x3, x7);
    WideVec       d0 = YSUB(x0, x4), d1 = YSUB(x1, x5), d2 = YSUB(x2, x6), d3 = YSUB(x3, x7);
    { /* d1 = [a | b] times W8^1: K8*[a + b | b - a] (fsign -1), K8*[a - b | b + a] */
      const WideVec w = YSWAP(d1), p = YADD(d1, w), q = YSUB(d1, w);
      d1 = YMUL(yK8, fsign < 0 ? YLOHI(p, q) : YLOHI(q, p));
    }
    { /* d3 times W8^3: -K8*[a - b | b + a] (fsign -1), -K8*[a + b | b - a] */
      const WideVec w = YSWAP(d3), p = YADD(d3, w), q = YSUB(d3, w);
      d3 = YMUL(ynK8, fsign < 0 ? YLOHI(q, p) : YLOHI(p, q));
    }
    { /* DFT-4 of the sums -> outputs 0, 2, 4, 6 */
      const WideVec t1 = YSUB(s0, s2), t2 = YADD(s0, s2), t3 = YADD(s1, s3), t4 = YMULI4(s1, s3);
      YPASS_ST(0, YADD(t2, t3));
      YPASS_ST(2, YADD_FSIGN(t1, t4));
      YPASS_ST(4, YSUB(t2, t3));
      YPASS_ST(6, YSUB_FSIGN(t1, t4));
    }
    { /* DFT-4 of the differences -> 1, 3, 5, 7; d2 times fsign*i:
         d0 + w = [d0r + d2i | d0i + d2r], d0 - w = [d0r - d2i | d0i - d2r] */
      const WideVec w = YSWAP(d2), p = YADD(d0, w), q = YSUB(d0, w);
      const WideVec t1 = fsign < 0 ? YLOHI(q, p) : YLOHI(p, q);
      const WideVec t2 = fsign < 0 ? YLOHI(p, q) : YLOHI(q, p);
      const WideVec t3 = YADD(d1, d3), t4 = YMULI4(d1, d3);
      YPASS_ST(1, YADD(t2, t3));
      YPASS_ST(3, YADD_FSIGN(t1, t4));
      YPASS_ST(5, YSUB(t2, t3));
      YPASS_ST(7, YSUB_FSIGN(t1, t4));
    }
  }

  /* passf8<Base | PF_ALL> if pf has PF_ALL and the layout prefetches,
     else passf8<Base> */
  template <int Base>
  static ALWAYS_INLINE(void) call_pf([[maybe_unused]] int pf, int ido, int l1,
                                     const Vec* RESTRICT cc, Vec* RESTRICT ch, Scalar fsign)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) passf8<Base | PF_ALL>(ido, l1, cc, ch, fsign);
      else passf8<Base>(ido, l1, cc, ch, fsign);
    } else {
      passf8<Base>(ido, l1, cc, ch, fsign);
    }
  }
  /* the loop of passb8_il with the flags Base, and PF_ALL if pf has it and
     the layout prefetches */
  template <int Base>
  static ALWAYS_INLINE(void) call_il([[maybe_unused]] int pf, int l1, const Vec* RESTRICT cc,
                                     Vec* RESTRICT ch)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) body<true>(l1, cc, ch, +1, Base | PF_ALL);
      else body<true>(l1, cc, ch, +1, Base);
    } else {
      body<true>(l1, cc, ch, +1, Base);
    }
  }
};

/*
  passf6 and passb6 merged here, fsign = -1 for passf6, +1 for passb6

  cffti1_ps puts a factor 6 only last, in place of the lone 2 and a 3, so
  as for passf8 the ido passed here is 2: each leg is one complex
  vector, and no twiddles. As 2 and 3 are coprime, the 6-point DFT needs
  no twiddles inside either (Good-Thomas): with the input index
  n = 3*n1 + 2*n2 mod 6 and the output index m = m1 mod 2, m = m2 mod 3,
  w6^(n*m) = (-1)^(n1*m1) * w3^(n2*m2). So a DFT-2 of each pair (x0, x3),
  (x2, x5), (x4, x1) (n1 = 0, 1 for n2 = 0, 1, 2), then a DFT-3 of the
  sums (m1 = 0) gives y0, y4, y2 and one of the differences (m1 = 1)
  y3, y1, y5 (m2 = 0, 1, 2). That is 32 vector adds, 4 multiply-adds and
  4 multiplies per k, for 6 legs; passf8 takes 52 adds and 4
  multiplies for its 8.

  A template of the layout L, as Cplx8.
*/
template <class L> struct Cplx6
{
  using Ops     = typename L::Ops;
  using Vec     = typename L::Vec;
  using Reg     = typename L::Reg;
  using Scalar  = typename L::Scalar;
  using WideVec = typename L::WideVec;
  /* the types of the kernels passf6<F>, and of passb6_il */
  using Kernel   = void(int ido, int l1, const Vec* cc, Vec* ch, Scalar fsign);
  using KernelIl = void(int l1, const Vec* cc, Vec* ch, int pf);

  template <bool Interleaved>
  static ALWAYS_INLINE(void) body(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar fsign, const int pf)
  {
    if constexpr (L::wide) {
      if (pf & PF_RI6) {
        body_ri<Interleaved>(l1, cc, ch, fsign, pf);
        return;
      }
    }
    static const Scalar taur  = (Scalar) -0.5;                   /* cos(2*pi/3) */
    static const Scalar taui  = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    const int           l1ido = 2 * l1;
    for (int k = 0; k < l1ido; k += 2, cc += 12, ch += 2) {
      PF_PREFETCH(pf, ch, 1);
      PF_PREFETCH(pf, ch + 1 * l1ido, 1);
      PF_PREFETCH(pf, ch + 2 * l1ido, 1);
      PF_PREFETCH(pf, ch + 3 * l1ido, 1);
      PF_PREFETCH(pf, ch + 4 * l1ido, 1);
      PF_PREFETCH(pf, ch + 5 * l1ido, 1);
      /* Load 6 inputs: cc[2*leg + 0] = real, cc[2*leg + 1] = imag */
      const Reg x0r = cc[0], x0i = cc[1];
      const Reg x1r = cc[2], x1i = cc[3];
      const Reg x2r = cc[4], x2i = cc[5];
      const Reg x3r = cc[6], x3i = cc[7];
      const Reg x4r = cc[8], x4i = cc[9];
      const Reg x5r = cc[10], x5i = cc[11];

      /* DFT-2 of (x0, x3), (x2, x5), (x4, x1) */
      const Reg s0r = VADD(x0r, x3r), s0i = VADD(x0i, x3i);
      const Reg s1r = VADD(x2r, x5r), s1i = VADD(x2i, x5i);
      const Reg s2r = VADD(x4r, x1r), s2i = VADD(x4i, x1i);
      const Reg d0r = VSUB(x0r, x3r), d0i = VSUB(x0i, x3i);
      const Reg d1r = VSUB(x2r, x5r), d1i = VSUB(x2i, x5i);
      const Reg d2r = VSUB(x4r, x1r), d2i = VSUB(x4i, x1i);

      /* DFT-3 of the sums -> y0, y4, y2. With c = s0 + taur*(s1 + s2) and
         u = taui*(s1 - s2): Y1 = c + fsign*j*u, Y2 = c - fsign*j*u */
      {
        const Reg tr = VADD(s1r, s2r), ti = VADD(s1i, s2i);
        const Reg cr = SVMADD(taur, tr, s0r), ci = SVMADD(taur, ti, s0i);
        const Reg ur = SVMUL(taui, VSUB(s1r, s2r)), ui = SVMUL(taui, VSUB(s1i, s2i));
        PASS_ST(0, VADD(s0r, tr), VADD(s0i, ti));
        PASS_ST(4, VSUB_FSIGN(cr, ui), VADD_FSIGN(ci, ur));
        PASS_ST(2, VADD_FSIGN(cr, ui), VSUB_FSIGN(ci, ur));
      }

      /* DFT-3 of the differences -> y3, y1, y5 */
      {
        const Reg tr = VADD(d1r, d2r), ti = VADD(d1i, d2i);
        const Reg cr = SVMADD(taur, tr, d0r), ci = SVMADD(taur, ti, d0i);
        const Reg ur = SVMUL(taui, VSUB(d1r, d2r)), ui = SVMUL(taui, VSUB(d1i, d2i));
        PASS_ST(3, VADD(d0r, tr), VADD(d0i, ti));
        PASS_ST(1, VSUB_FSIGN(cr, ui), VADD_FSIGN(ci, ur));
        PASS_ST(5, VADD_FSIGN(cr, ui), VSUB_FSIGN(ci, ur));
      }
    }
  }

  template <int F>
  static NEVER_INLINE(void) passf6([[maybe_unused]] int ido, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch, Scalar fsign)
  {
    assert(ido == 2);
    if (fsign < 0) {
      body<false>(l1, cc, ch, -1, F);
    } else {
      body<false>(l1, cc, ch, +1, F);
    }
  }

  /* the backward pass with its output interleaved, as Cplx4::passb4_il */
  static NEVER_INLINE(void) passb6_il(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, int pf)
  {
    if constexpr (L::wide) {
      if (pf & PF_RI6) {
        call_il<PF_RI6>(pf, l1, cc, ch);
        return;
      }
    }
    call_il<0>(pf, l1, cc, ch);
  }

  /* the kernel for the pass: as Cplx8::call(), with PF_RI6 in place of
     PF_RI8 */
  static ALWAYS_INLINE(void) call(int pf, int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  Scalar fsign)
  {
    if constexpr (L::wide) {
      if (pf & PF_RI6) call_pf<PF_RI6>(pf, ido, l1, cc, ch, fsign);
      else call_pf<0>(pf, ido, l1, cc, ch, fsign);
    } else {
      call_pf<0>(pf, ido, l1, cc, ch, fsign);
    }
  }

private:
  /* body on [re | im], as Cplx8::bfly_ri: of a DFT-3, with c and u as in
     body and w = u with its halves swapped, c + w = [cr + ui | ci + ur] and
     c - w = [cr - ui | ci - ur] give Y1 and Y2 */
  template <bool Interleaved>
  static ALWAYS_INLINE(void) body_ri(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                     const Scalar fsign, const int pf)
  {
    static const Scalar taur  = (Scalar) -0.5;
    static const Scalar taui  = (Scalar) 0.86602540378443864676;
    const WideVec       ytaur = YSPLAT(taur), ytaui = YSPLAT(taui);
    const int           l1ido = 2 * l1;
    for (int k = 0; k < l1ido; k += 2, cc += 12, ch += 2) {
      PF_PREFETCH(pf, ch, 1);
      PF_PREFETCH(pf, ch + 1 * l1ido, 1);
      PF_PREFETCH(pf, ch + 2 * l1ido, 1);
      PF_PREFETCH(pf, ch + 3 * l1ido, 1);
      PF_PREFETCH(pf, ch + 4 * l1ido, 1);
      PF_PREFETCH(pf, ch + 5 * l1ido, 1);
      const WideVec x0 = YLOAD(cc), x1 = YLOAD(cc + 2), x2 = YLOAD(cc + 4);
      const WideVec x3 = YLOAD(cc + 6), x4 = YLOAD(cc + 8), x5 = YLOAD(cc + 10);
      const WideVec s0 = YADD(x0, x3), s1 = YADD(x2, x5), s2 = YADD(x4, x1);
      const WideVec d0 = YSUB(x0, x3), d1 = YSUB(x2, x5), d2 = YSUB(x4, x1);
      { /* DFT-3 of the sums -> 0, 4, 2 */
        const WideVec t = YADD(s1, s2), c = YFMADD(ytaur, t, s0), u = YMUL(ytaui, YSUB(s1, s2));
        const WideVec w = YSWAP(u), p = YADD(c, w), q = YSUB(c, w);
        YPASS_ST(0, YADD(s0, t));
        YPASS_ST(4, fsign < 0 ? YLOHI(p, q) : YLOHI(q, p));
        YPASS_ST(2, fsign < 0 ? YLOHI(q, p) : YLOHI(p, q));
      }
      { /* DFT-3 of the differences -> 3, 1, 5 */
        const WideVec t = YADD(d1, d2), c = YFMADD(ytaur, t, d0), u = YMUL(ytaui, YSUB(d1, d2));
        const WideVec w = YSWAP(u), p = YADD(c, w), q = YSUB(c, w);
        YPASS_ST(3, YADD(d0, t));
        YPASS_ST(1, fsign < 0 ? YLOHI(p, q) : YLOHI(q, p));
        YPASS_ST(5, fsign < 0 ? YLOHI(q, p) : YLOHI(p, q));
      }
    }
  }

  /* passf6<Base | PF_ALL> if pf has PF_ALL and the layout prefetches,
     else passf6<Base> */
  template <int Base>
  static ALWAYS_INLINE(void) call_pf([[maybe_unused]] int pf, int ido, int l1,
                                     const Vec* RESTRICT cc, Vec* RESTRICT ch, Scalar fsign)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) passf6<Base | PF_ALL>(ido, l1, cc, ch, fsign);
      else passf6<Base>(ido, l1, cc, ch, fsign);
    } else {
      passf6<Base>(ido, l1, cc, ch, fsign);
    }
  }
  /* the loop of passb6_il with the flags Base, and PF_ALL if pf has it and
     the layout prefetches */
  template <int Base>
  static ALWAYS_INLINE(void) call_il([[maybe_unused]] int pf, int l1, const Vec* RESTRICT cc,
                                     Vec* RESTRICT ch)
  {
    if constexpr (L::prefetch) {
      if (pf & PF_ALL) body<true>(l1, cc, ch, +1, Base | PF_ALL);
      else body<true>(l1, cc, ch, +1, Base);
    } else {
      body<true>(l1, cc, ch, +1, Base);
    }
  }
};
} /* namespace */
#undef PASS_ST
#undef YPASS_ST
#undef PF_PREFETCH8
#undef Y_RI8_ALIASED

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
    for (int k = 0; k < l1ido; k += ido) {
      const Reg a = cc[k], b = cc[k + l1ido];
      ch[2 * k]             = VADD(a, b);
      ch[2 * (k + ido) - 1] = VSUB(a, b);
    }
    if (ido < 2) return;
    if (ido != 2) {
      for (int k = 0; k < l1ido; k += ido) {
        for (int i = 2; i < ido; i += 2) {
          PF_PREFETCH(pf, ch + i - 1 + 2 * k, 1);
          PF_PREFETCH(pf, ch + 2 * (k + ido) - i - 1, -1);
          Reg       tr2 = cc[i - 1 + k + l1ido], ti2 = cc[i + k + l1ido];
          const Reg br = cc[i - 1 + k], bi = cc[i + k];
          VCPLXMULCONJ(tr2, ti2, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
          ch[i + 2 * k]             = VADD(bi, ti2);
          ch[2 * (k + ido) - i]     = VSUB(ti2, bi);
          ch[i - 1 + 2 * k]         = VADD(br, tr2);
          ch[2 * (k + ido) - i - 1] = VSUB(br, tr2);
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < l1ido; k += ido) {
      ch[2 * k + ido]     = SVMUL(minus_one, cc[ido - 1 + k + l1ido]);
      ch[2 * k + ido - 1] = cc[k + ido - 1];
    }
  }

  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const int pf)
  {
    static const Scalar minus_two = -2;
    const int           l1ido     = l1 * ido;
    for (int k = 0; k < l1ido; k += ido) {
      const Reg a = cc[2 * k], b = cc[2 * (k + ido) - 1];
      ch[k]         = VADD(a, b);
      ch[k + l1ido] = VSUB(a, b);
    }
    if (ido < 2) return;
    if (ido != 2) {
      for (int k = 0; k < l1ido; k += ido) {
        for (int i = 2; i < ido; i += 2) {
          PF_PREFETCH(pf, ch + i - 1 + k, 1);
          PF_PREFETCH(pf, ch + i - 1 + k + l1ido, 1);
          const Reg a = cc[i - 1 + 2 * k], b = cc[2 * (k + ido) - i - 1];
          const Reg c = cc[i + 0 + 2 * k], d = cc[2 * (k + ido) - i + 0];
          ch[i - 1 + k] = VADD(a, b);
          Reg tr2       = VSUB(a, b);
          ch[i + 0 + k] = VSUB(c, d);
          Reg ti2       = VADD(c, d);
          VCPLXMUL(tr2, ti2, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
          ch[i - 1 + k + l1ido] = tr2;
          ch[i + 0 + k + l1ido] = ti2;
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < l1ido; k += ido) {
      const Reg a = cc[2 * k + ido - 1], b = cc[2 * k + ido];
      ch[k + ido - 1]         = VADD(a, a);
      ch[k + ido - 1 + l1ido] = SVMUL(minus_two, b);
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
  rffti1_ps can put a radix-8 or radix-6 pass last, after the 3s and 5s.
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
    int i; /* here, not in the loop, where Clang makes other code of it */
    for (int k = 0; k < l1; k++) {
      for (i = 2; i < ido; i += 2) {
        const int ic = ido - i;
        PF_PREFETCH(pf, ch + i - 1 + 3 * k * ido, 1);
        PF_PREFETCH(pf, ch + i - 1 + (3 * k + 2) * ido, 1);
        PF_PREFETCH(pf, ch + ic - 1 + (3 * k + 1) * ido, -1);
        const Reg wr1 = LD_PS1(wa1[i - 2]), wi1 = LD_PS1(wa1[i - 1]);
        Reg       dr2 = cc[i - 1 + (k + l1) * ido], di2 = cc[i + (k + l1) * ido];
        VCPLXMULCONJ(dr2, di2, wr1, wi1);

        const Reg wr2 = LD_PS1(wa2[i - 2]), wi2 = LD_PS1(wa2[i - 1]);
        Reg       dr3 = cc[i - 1 + (k + l1 * 2) * ido], di3 = cc[i + (k + l1 * 2) * ido];
        VCPLXMULCONJ(dr3, di3, wr2, wi2);

        RADF3_BFLY(cc[i - 1 + k * ido], cc[i + k * ido], ch[i - 1 + 3 * k * ido],
                   ch[i + 3 * k * ido], ch[ic - 1 + (3 * k + 1) * ido], ch[ic + (3 * k + 1) * ido],
                   ch[i - 1 + (3 * k + 2) * ido], ch[i + (3 * k + 2) * ido]);
      }
      if (even) {
        /* the Nyquist terms x_j (see above): with W = exp(-i*pi/3),
           X0 = x0 + x1 W + x2 W^2 = x0 + (x1 - x2)/2 - i sin(pi/3) (x1 + x2)
           and X1 = x0 - x1 + x2 */
        const Reg x0                    = cc[ido - 1 + k * ido];
        const Reg x1                    = cc[ido - 1 + (k + l1) * ido];
        const Reg x2                    = cc[ido - 1 + (k + 2 * l1) * ido];
        const Reg d                     = VSUB(x2, x1);
        ch[ido - 1 + 3 * k * ido]       = SVMADD(taur, d, x0);             /* Re X0 */
        ch[(3 * k + 1) * ido]           = SVMUL(minus_taui, VADD(x1, x2)); /* Im X0 */
        ch[ido - 1 + (3 * k + 2) * ido] = VADD(x0, d);                     /* X1 */
      }
    }
  }

  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* wa1, const Scalar* wa2, const int pf)
  {
    static const Scalar taur = (Scalar) -0.5;                   /* cos(2*pi/3)   */
    static const Scalar taui = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    for (int k = 0; k < l1; k++) {
      const Reg cr2         = VADD(cc[(k + l1) * ido], cc[(k + 2 * l1) * ido]);
      ch[3 * k * ido]       = VADD(cc[k * ido], cr2);
      ch[(3 * k + 2) * ido] = SVMUL(taui, VSUB(cc[(k + l1 * 2) * ido], cc[(k + l1) * ido]));
      ch[ido - 1 + (3 * k + 1) * ido] = SVMADD(taur, cr2, cc[k * ido]);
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
    int i; /* as in rowsf */
    for (int k = 0; k < l1; k++) {
      for (i = 2; i < ido; i += 2) {
        const int ic = ido - i;
        PF_PREFETCH(pf, ch + i - 1 + k * ido, 1);
        PF_PREFETCH(pf, ch + i - 1 + (k + l1) * ido, 1);
        PF_PREFETCH(pf, ch + i - 1 + (k + 2 * l1) * ido, 1);
        RADB3_BFLY(cc[i - 1 + 3 * k * ido], cc[i + 3 * k * ido], cc[ic - 1 + (3 * k + 1) * ido],
                   cc[ic + (3 * k + 1) * ido], cc[i - 1 + (3 * k + 2) * ido],
                   cc[i + (3 * k + 2) * ido], LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]),
                   LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]), ch[i - 1 + k * ido], ch[i + k * ido],
                   ch[i - 1 + (k + l1) * ido], ch[i + (k + l1) * ido],
                   ch[i - 1 + (k + 2 * l1) * ido], ch[i + (k + 2 * l1) * ido]);
      }
      if (even) {
        /* the Nyquist terms, from Re X0, Im X0 and X1 (see above):
           x0 = 2 Re X0 + X1, x1, x2 = +-(Re X0 - X1) - sqrt(3) Im X0 */
        const Reg r                      = cc[ido - 1 + 3 * k * ido];
        const Reg im                     = cc[(3 * k + 1) * ido];
        const Reg q                      = cc[ido - 1 + (3 * k + 2) * ido];
        const Reg d                      = VSUB(r, q);
        const Reg w                      = SVMUL(minus_taui_2, im);
        ch[ido - 1 + k * ido]            = VADD(VADD(r, r), q);
        ch[ido - 1 + (k + l1) * ido]     = VADD(d, w);
        ch[ido - 1 + (k + 2 * l1) * ido] = VSUB(w, d);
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
      Reg tr2                = cc[ido - 1 + (3 * k + 1) * ido];
      tr2                    = VADD(tr2, tr2);
      const Reg cr2          = SVMADD(taur, tr2, cc[3 * k * ido]);
      ch[k * ido]            = VADD(cc[3 * k * ido], tr2);
      const Reg ci3          = SVMUL(taui_2, cc[(3 * k + 2) * ido]);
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
  kernels built are those that they can pick, instantiated in
  pffft_priv_impl.h:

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

  rffti1_ps puts a factor 8 only last, in place of the lone 2 and a 4.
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

  rffti1_ps puts a factor 6 only last, in place of the lone 2 and a 3,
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

/*
  The 4x4 blocks of the complex finalize (after the forward passes) and
  preprocess (before the backward ones), each shared by its three loops:
  cplx_finalize, cplx_finalize_block and split_cplx_last_block, and
  cplx_preprocess, cplx_reorder_preprocess and SplitTop::pre_group.
  Macros, for the reason and with the rules given above PASSF3_BFLY: an
  always-inline function that took the 8 loaded vectors changed the code
  of its callers (with clang for x86-64 SSE, an inner loop of
  split_cplx_last went from 21 to 30 instructions, with more stack
  accesses; with clang for Windows on x64, the loop of
  cplx_reorder_preprocess got longer). They use the caller's temporaries
  sr0, dr0, sr1, dr1, si0, di0, si1 and di1 by name. All these users are
  built for four lanes only; all but SplitTop::pre_group are in
  pffft_priv_impl.h, which also undefines the macros.

  CPLX_FINALIZE_4X4: r0..i3 are the block's 8 vectors, which it transposes
  in place, and w[k*6+0] to w[k*6+5] the twiddles of block k. The real part
  of element 4k+q goes to d0, d2, d4 or d6 (q = 0..3), its imaginary part
  to d1, d3, d5 or d7. After the twiddles, each column is

      [1   1   1   1   0   0   0   0]   [r0]
      [1   0  -1   0   0  -1   0   1]   [r1]
      [1  -1   1  -1   0   0   0   0]   [r2]
      [1   0  -1   0   0   1   0  -1]   [r3]
      [0   0   0   0   1   1   1   1] * [i0]
      [0   1   0  -1   1   0  -1   0]   [i1]
      [0   0   0   0   1  -1   1  -1]   [i2]
      [0  -1   0   1   1   0  -1   0]   [i3]

  CPLX_PREPROCESS_4X4, its inverse, works in place on r0..i3; w0 to w5 are
  the twiddles of the block.
*/
#define CPLX_FINALIZE_4X4(r0, i0, r1, i1, r2, i2, r3, i3, w, k, d0, d1, d2, d3, d4, d5, d6, d7) \
  VTRANSPOSE4(r0, r1, r2, r3);                                                                  \
  VTRANSPOSE4(i0, i1, i2, i3);                                                                  \
  VCPLXMUL(r1, i1, w[k * 6 + 0], w[k * 6 + 1]);                                                 \
  VCPLXMUL(r2, i2, w[k * 6 + 2], w[k * 6 + 3]);                                                 \
  VCPLXMUL(r3, i3, w[k * 6 + 4], w[k * 6 + 5]);                                                 \
  sr0 = VADD(r0, r2);                                                                           \
  dr0 = VSUB(r0, r2);                                                                           \
  sr1 = VADD(r1, r3);                                                                           \
  dr1 = VSUB(r1, r3);                                                                           \
  si0 = VADD(i0, i2);                                                                           \
  di0 = VSUB(i0, i2);                                                                           \
  si1 = VADD(i1, i3);                                                                           \
  di1 = VSUB(i1, i3);                                                                           \
  d0  = VADD(sr0, sr1);                                                                         \
  d1  = VADD(si0, si1);                                                                         \
  d2  = VADD(dr0, di1);                                                                         \
  d3  = VSUB(di0, dr1);                                                                         \
  d4  = VSUB(sr0, sr1);                                                                         \
  d5  = VSUB(si0, si1);                                                                         \
  d6  = VSUB(dr0, di1);                                                                         \
  d7  = VADD(di0, dr1)

#define CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3, w0, w1, w2, w3, w4, w5) \
  sr0 = VADD(r0, r2);                                                               \
  dr0 = VSUB(r0, r2);                                                               \
  sr1 = VADD(r1, r3);                                                               \
  dr1 = VSUB(r1, r3);                                                               \
  si0 = VADD(i0, i2);                                                               \
  di0 = VSUB(i0, i2);                                                               \
  si1 = VADD(i1, i3);                                                               \
  di1 = VSUB(i1, i3);                                                               \
  r0  = VADD(sr0, sr1);                                                             \
  i0  = VADD(si0, si1);                                                             \
  r1  = VSUB(dr0, di1);                                                             \
  i1  = VADD(di0, dr1);                                                             \
  r2  = VSUB(sr0, sr1);                                                             \
  i2  = VSUB(si0, si1);                                                             \
  r3  = VADD(dr0, di1);                                                             \
  i3  = VSUB(di0, dr1);                                                             \
  VCPLXMULCONJ(r1, i1, w0, w1);                                                     \
  VCPLXMULCONJ(r2, i2, w2, w3);                                                     \
  VCPLXMULCONJ(r3, i3, w4, w5);                                                     \
  VTRANSPOSE4(r0, r1, r2, r3);                                                      \
  VTRANSPOSE4(i0, i1, i2, i3)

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
  call_il() and the list of instances (in pffft_priv_impl.h).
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
