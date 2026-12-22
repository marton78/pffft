/* Part of pffft_priv_impl.h: its code that moves to C++, one family of
   kernels at a time, formatted with clang-format (.clang-format).
   pffft_priv_impl.h shrinks as this file grows, and goes once it is empty.

   Not a header of its own: pffft_priv_impl.h includes it once, where its
   code stood, after the macros and types that it uses. The place keeps the
   order of the functions in each copy, on which GCC's folding and cloning
   of them depend. Where the functions that a template replaces stood
   further down in pffft_priv_impl.h, its kernels are instantiated there:
   that line, not the template, decides their place. */

/* the layout of this copy as a C++ type, for the kernels that are
   templates of it */
#include "pffft_layout.hpp"

extern "C++"
{
namespace {
/*
  The complex radix-2 pass, forward (fsign = -1) and backward (+1), a
  template of the layout L (pffft_layout.hpp). passf2 is its only kernel,
  without flags (PF_ALL, ...), so a pass calls it directly. fsign is only a
  factor of the twiddles here, and stays a variable.
*/
template <class L> struct Cplx2
{
  using Vec    = typename L::Vec;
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
          Vec       tr2 = VSUB(cc[i + 0], cc[i + ido + 0]);
          Vec       ti2 = VSUB(cc[i + 1], cc[i + ido + 1]);
          const Vec wr  = LD_PS1(wa1[i]);
          const Vec wi  = VMUL(LD_PS1(fsign), LD_PS1(wa1[i + 1]));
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
} /* extern "C++" */

/*
  passf3 and passb3 has been merged here (Cplx3), fsign = -1 for passf3, +1 for passb3

  The radix-3/5 twiddle constants are written as full-precision double literals
  without an 'f' suffix, for when this file is compiled with '#define float double'.
  In the float build, the values round to the same floats as the old suffixed literals.

  ido == 2 (one complex vector per leg) is the last pass of a complex
  transform whose Ncvec has no factor 4, which is only possible with
  SIMD_SZ == 1 (cffti1_ps). The loop then runs once per k, with the
  twiddles 1 and 0 that cffti1_ps writes for the first element of each leg.
*/
extern "C++"
{
namespace {
/*
  The complex radix-3 pass, a template of the layout L (pffft_layout.hpp):
  body is its loop, which takes the sign fsign (-1 forward, +1 backward)
  and the flags pf of the pass (PF_ALL: the prefetches); passf3<F>, out
  of line, is the kernel that a pass calls, which takes fsign and inlines
  body with its sign and the flags F as constants, so that fsign*wa[i+1]
  of the twiddles is a negation or nothing, as in passf4 and passf8_ps;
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
  using Vec    = typename L::Vec;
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
    Vec       tr2, ti2, cr2, ci2, cr3, ci3, dr2, di2, dr3, di3;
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

  /* passf3<PF_ALL> if pf has PF_ALL and the backend prefetches, else
     passf3<0> */
  static ALWAYS_INLINE(void) call([[maybe_unused]] int pf, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa1, const Scalar* wa2,
                                  Scalar fsign)
  {
    if constexpr (L::Backend::prefetch) {
      if (pf & PF_ALL) passf3<PF_ALL>(ido, l1, cc, ch, wa1, wa2, fsign);
      else passf3<0>(ido, l1, cc, ch, wa1, wa2, fsign);
    } else {
      passf3<0>(ido, l1, cc, ch, wa1, wa2, fsign);
    }
  }
};
/* the kernels, instantiated where the functions they replace stood: as
   instances made at the end of the file, gcc folds and clones them
   otherwise than it did those functions. A kernel that call() picks and
   that is not listed here is still made, there: the list follows call() */
template Cplx3<SimdLayout>::Kernel Cplx3<SimdLayout>::passf3<0>;
#if PF_ON
template Cplx3<SimdLayout>::Kernel Cplx3<SimdLayout>::passf3<PF_ALL>;
#endif
} /* namespace */
} /* extern "C++" */

/* the radix-4 butterfly of Cplx4::body (and split_top_loop) for one element:
   its inputs c[j*s], c[j*s + 1] (j = 0..3), its twiddles w1..w3 (re, im);
   output j to d[j*ds], d[j*ds + 1], each stored as soon as it is computed
   (the plain loops store into ch, the whole-line ones into a local block) */
static ALWAYS_INLINE(void) passf4_bfly_ps(const v4sf* RESTRICT c, int s, const float* w1,
                                          const float* w2, const float* w3, const float fsign,
                                          v4sf* RESTRICT d, int ds)
{
  const v4sf tr1 = VSUB(c[0], c[2 * s + 0]);
  const v4sf tr2 = VADD(c[0], c[2 * s + 0]);
  const v4sf ti1 = VSUB(c[1], c[2 * s + 1]);
  const v4sf ti2 = VADD(c[1], c[2 * s + 1]);
  const v4sf tr4 = VSUB(c[3 * s + 1], c[1 * s + 1]); /* times fsign below */
  const v4sf ti4 = VSUB(c[1 * s + 0], c[3 * s + 0]);
  const v4sf tr3 = VADD(c[s + 0], c[3 * s + 0]);
  const v4sf ti3 = VADD(c[s + 1], c[3 * s + 1]);

  d[0]     = VADD(tr2, tr3);
  v4sf cr3 = VSUB(tr2, tr3);
  d[1]     = VADD(ti2, ti3);
  v4sf ci3 = VSUB(ti2, ti3);

  v4sf        cr2 = VADD_FSIGN(tr1, tr4);
  v4sf        cr4 = VSUB_FSIGN(tr1, tr4);
  v4sf        ci2 = VADD_FSIGN(ti1, ti4);
  v4sf        ci4 = VSUB_FSIGN(ti1, ti4);
  const float wr1 = w1[0];
  const float wi1 = fsign * w1[1];
  VCPLXMUL(cr2, ci2, LD_PS1(wr1), LD_PS1(wi1));
  const float wr2 = w2[0];
  const float wi2 = fsign * w2[1];
  d[ds]           = cr2;
  d[ds + 1]       = ci2;

  VCPLXMUL(cr3, ci3, LD_PS1(wr2), LD_PS1(wi2));
  const float wr3 = w3[0];
  const float wi3 = fsign * w3[1];
  d[2 * ds]       = cr3;
  d[2 * ds + 1]   = ci3;

  VCPLXMUL(cr4, ci4, LD_PS1(wr3), LD_PS1(wi3));
  d[3 * ds]     = cr4;
  d[3 * ds + 1] = ci4;
}

/* the butterfly of Cplx4::body with ido == 2 (no twiddles) for the block c:
   output j to d[j*ds], d[j*ds + 1] */
static ALWAYS_INLINE(void) passf4_bfly2_ps(const v4sf* RESTRICT c, const float fsign,
                                           v4sf* RESTRICT d, int ds)
{
  constexpr int ido = 2;
  const v4sf    tr1 = VSUB(c[0], c[2 * ido + 0]);
  const v4sf    tr2 = VADD(c[0], c[2 * ido + 0]);
  const v4sf    ti1 = VSUB(c[1], c[2 * ido + 1]);
  const v4sf    ti2 = VADD(c[1], c[2 * ido + 1]);
  const v4sf    ti4 = VSUB(c[1 * ido + 0], c[3 * ido + 0]); /* times fsign below */
  const v4sf    tr4 = VSUB(c[3 * ido + 1], c[1 * ido + 1]);
  const v4sf    tr3 = VADD(c[ido + 0], c[3 * ido + 0]);
  const v4sf    ti3 = VADD(c[ido + 1], c[3 * ido + 1]);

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
static ALWAYS_INLINE(void) passf4_steps_ps(int ido, int l1, const v4sf* RESTRICT cc,
                                           v4sf* RESTRICT ch, const float* wa1, const float* wa2,
                                           const float* wa3, const float fsign, const int pf,
                                           const int e)
{
  const int l1ido = l1 * ido;
  /* with e == 2: the outputs of the step's two elements (here, not in
     the loops, where GCC picks another loop test) */
  v4sf o[8], q[8];
  if (ido == 2) {
    for (int k = 0; k < l1ido; k += e * ido, ch += e * ido, cc += 4 * e * ido) {
      PF_PREFETCH(pf, ch, 1);
      PF_PREFETCH(pf, ch + 1 * l1ido, 1);
      PF_PREFETCH(pf, ch + 2 * l1ido, 1);
      PF_PREFETCH(pf, ch + 3 * l1ido, 1);
      if (e == 1) {
        passf4_bfly2_ps(cc, fsign, ch, l1ido);
        continue;
      }
      passf4_bfly2_ps(cc, fsign, o, 2);
      passf4_bfly2_ps(cc + 4 * ido, fsign, q, 2);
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
        passf4_bfly_ps(cc + i, ido, wa1 + i, wa2 + i, wa3 + i, fsign, ch + i, l1ido);
        continue;
      }
      passf4_bfly_ps(cc + i, ido, wa1 + i, wa2 + i, wa3 + i, fsign, o, 2);
      passf4_bfly_ps(cc + i + 2, ido, wa1 + i + 2, wa2 + i + 2, wa3 + i + 2, fsign, q, 2);
      for (int j = 0; j < 4; ++j) {
        ch[i + j * l1ido]     = o[2 * j];
        ch[i + j * l1ido + 1] = o[2 * j + 1];
        ch[i + j * l1ido + 2] = q[2 * j];
        ch[i + j * l1ido + 3] = q[2 * j + 1];
      }
    }
  }
}

#if PF_WIDE
/* Cplx4::body for ido > 2 and an even l1: rows k and k+1 in each register
   (see PF_WIDE). Input j of element i/2 of row k is cc[i + j*ido], of row
   k+1 cc[i + (j+4)*ido]; output j goes to ch[i + j*l1ido], of row k+1 to
   ch[i + j*l1ido + ido]. Three input and four output pointers, stepped
   together, keep the sixteen streams in registers with gcc and MSVC. */
static ALWAYS_INLINE(void) passf4_rows2_ps(int ido, int l1, const v4sf* RESTRICT cc,
                                           v4sf* RESTRICT ch, const float* wa1, const float* wa2,
                                           const float* wa3, const float fsign, const int pf)
{
  const int l1ido = l1 * ido;
  for (int k = 0; k < l1ido; k += 2 * ido, ch += 2 * ido, cc += 8 * ido) {
    /* block m = 0..7 (input j of row k, then of row k+1) at cc + m*ido */
    const v4sf* b0 = cc;
    const v4sf* b3 = cc + 3 * ido;
    const v4sf* b6 = cc + 6 * ido;
    v4sf*       o0 = ch;
    v4sf*       o1 = ch + l1ido;
    v4sf*       o2 = ch + 2 * l1ido;
    v4sf*       o3 = ch + 3 * l1ido;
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
      const v8sf x0r = yload2(b0, b0 + 4 * ido);
      const v8sf x0i = yload2(b0 + 1, b0 + 4 * ido + 1);
      const v8sf x1r = yload2(b0 + ido, b3 + 2 * ido);
      const v8sf x1i = yload2(b0 + ido + 1, b3 + 2 * ido + 1);
      const v8sf x2r = yload2(b0 + 2 * ido, b6);
      const v8sf x2i = yload2(b0 + 2 * ido + 1, b6 + 1);
      const v8sf x3r = yload2(b3, b3 + 4 * ido);
      const v8sf x3i = yload2(b3 + 1, b3 + 4 * ido + 1);
      /* passf4_bfly_ps */
      const v8sf tr1 = YSUB(x0r, x2r);
      const v8sf tr2 = YADD(x0r, x2r);
      const v8sf ti1 = YSUB(x0i, x2i);
      const v8sf ti2 = YADD(x0i, x2i);
      const v8sf tr4 = YSUB(x3i, x1i);
      const v8sf ti4 = YSUB(x1r, x3r);
      const v8sf tr3 = YADD(x1r, x3r);
      const v8sf ti3 = YADD(x1i, x3i);
      ystore2(o0, o0 + ido, YADD(tr2, tr3));
      ystore2(o0 + 1, o0 + ido + 1, YADD(ti2, ti3));
      v8sf cr3 = YSUB(tr2, tr3);
      v8sf ci3 = YSUB(ti2, ti3);
      v8sf cr2 = YADD_FSIGN(tr1, tr4);
      v8sf cr4 = YSUB_FSIGN(tr1, tr4);
      v8sf ci2 = YADD_FSIGN(ti1, ti4);
      v8sf ci4 = YSUB_FSIGN(ti1, ti4);
      v8sf wr  = YSET1(wa1 + i);
      v8sf wi  = YSET1(wa1 + i + 1);
      YCPLXMUL_FSIGN(cr2, ci2, wr, wi);
      ystore2(o1, o1 + ido, cr2);
      ystore2(o1 + 1, o1 + ido + 1, ci2);
      wr = YSET1(wa2 + i);
      wi = YSET1(wa2 + i + 1);
      YCPLXMUL_FSIGN(cr3, ci3, wr, wi);
      ystore2(o2, o2 + ido, cr3);
      ystore2(o2 + 1, o2 + ido + 1, ci3);
      wr = YSET1(wa3 + i);
      wi = YSET1(wa3 + i + 1);
      YCPLXMUL_FSIGN(cr4, ci4, wr, wi);
      ystore2(o3, o3 + ido, cr4);
      ystore2(o3 + 1, o3 + ido + 1, ci4);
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
   register (see PF_WIDE), e of them per step: 2 with PF_LINES, so that each
   output stream gets a whole 64-byte line, its two halves stored one after
   the other, as passf4_steps_ps stores its four vectors. */
static ALWAYS_INLINE(void) passf4_ri2_ps(int l1, const v4sf* RESTRICT cc, v4sf* RESTRICT ch,
                                         const float fsign, const int pf, const int e)
{
  const int l1ido = 2 * l1;
  if (e == 2) {
    for (int k = 0; k < l1ido; k += 4, ch += 4, cc += 16) {
      v8sf y0, y1, y2, y3, z0, z1, z2, z3;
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
      const float* c  = (const float*) (cc + 8 * s);
      float*       d  = (float*) (ch + 2 * s);
      v8sf         c0 = YLOAD(c), c1 = YLOAD(c + 8), c2 = YLOAD(c + 16), c3 = YLOAD(c + 24);
      v8sf         t1 = YSUB(c0, c2), t2 = YADD(c0, c2), t3 = YADD(c1, c3), t4 = YMULI4(c1, c3);
      YSTORE(d, YADD(t2, t3));
      YSTORE(d + 4 * l1ido, YADD_FSIGN(t1, t4));
      YSTORE(d + 8 * l1ido, YSUB(t2, t3));
      YSTORE(d + 12 * l1ido, YSUB_FSIGN(t1, t4));
    }
  }
}
#endif

extern "C++"
{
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
    passf4<PF_ALL>               with the prefetches (Backend::prefetch)
    passf4<PF_LINES>, + PF_ALL   whole-line stores (L::whole_lines)
    passf4<PF_ROWS>, + PF_ALL    the row kernels (PF_WIDE)
    passf4<PF_RI4>, + PF_ALL, + PF_LINES, + both
                                 the [re | im] kernels of the last pass
                                 (ido == 2; PF_WIDE)
*/
template <class L> struct Cplx4
{
  using Vec    = typename L::Vec;
  using Scalar = typename L::Scalar;
  /* the type of the kernels passf4<F> */
  using Kernel = void(int ido, int l1, const Vec* cc, Vec* ch, const Scalar* wa1, const Scalar* wa2,
                      const Scalar* wa3, Scalar fsign);

  static ALWAYS_INLINE(void) body(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  const Scalar fsign, const int pf)
  {
    /* fsign == -1 for forward transform and +1 for backward transform */
#if PF_WIDE
    if (pf & PF_RI4) {
      assert(ido == 2);
      if ((pf & PF_LINES) && l1 % 2 == 0) passf4_ri2_ps(l1, cc, ch, fsign, pf, 2);
      else passf4_ri2_ps(l1, cc, ch, fsign, pf, 1);
      return;
    }
    if ((pf & PF_ROWS) && ido > 2 && l1 % 2 == 0) {
      passf4_rows2_ps(ido, l1, cc, ch, wa1, wa2, wa3, fsign, pf);
      return;
    }
#endif
    if ((pf & PF_LINES) && sizeof(Vec) == 16 && (ido == 2 ? l1 % 2 == 0 : ido % 4 == 0))
      passf4_steps_ps(ido, l1, cc, ch, wa1, wa2, wa3, fsign, pf, 2);
    else passf4_steps_ps(ido, l1, cc, ch, wa1, wa2, wa3, fsign, pf, 1);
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

  /* the kernel for the pass: where ido == 2 and pf has PF_RI4, the
     [re | im] kernel; else, where pf has PF_ROWS without PF_LINES and the
     pass has two rows to pair (ido > 2, l1 even), the row kernel; else the
     four-lane loop. Each with whole-line stores if pf has PF_LINES (but
     the row kernel, which has none) and with the prefetches if pf has
     PF_ALL, where they are built. The same order of tests as before, on
     the same ido and l1 that the kernel gets. */
  static ALWAYS_INLINE(void) call(int pf, int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* wa1, const Scalar* wa2, const Scalar* wa3,
                                  Scalar fsign)
  {
#if PF_WIDE
    if (ido == 2 && (pf & PF_RI4)) {
      call_ln<PF_RI4>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
    } else if ((pf & (PF_ROWS | PF_LINES)) == PF_ROWS && ido > 2 && l1 % 2 == 0) {
      call_pf<PF_ROWS>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
    } else {
      call_ln<0>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
    }
#else
    call_ln<0>(pf, ido, l1, cc, ch, wa1, wa2, wa3, fsign);
#endif
  }

private:
  /* passf4<Base | PF_ALL> if pf has PF_ALL and the backend prefetches,
     else passf4<Base> */
  template <int Base>
  static ALWAYS_INLINE(void) call_pf([[maybe_unused]] int pf, int ido, int l1,
                                     const Vec* RESTRICT cc, Vec* RESTRICT ch, const Scalar* wa1,
                                     const Scalar* wa2, const Scalar* wa3, Scalar fsign)
  {
    if constexpr (L::Backend::prefetch) {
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
};
/* the kernels, instantiated here as those of Cplx3 */
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<0>;
#if PF_ON
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL>;
#endif
#if LN_ON
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_LINES>;
#endif
#if PF_ON && LN_ON
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL | PF_LINES>;
#endif
#if PF_WIDE
/* the row kernels (PF_ROWS), with and without the prefetches */
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ROWS>;
#  if PF_ON
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL | PF_ROWS>;
#  endif
/* the [re | im] kernel of the last pass (PF_RI4; ido == 2), with and
   without the prefetches and whole-line stores */
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_RI4>;
#  if PF_ON
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL | PF_RI4>;
#  endif
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_LINES | PF_RI4>;
#  if PF_ON
template Cplx4<SimdLayout>::Kernel Cplx4<SimdLayout>::passf4<PF_ALL | PF_LINES | PF_RI4>;
#  endif
#endif
} /* namespace */
} /* extern "C++" */

extern "C++"
{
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
  using Vec    = typename L::Vec;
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
    Vec ci2, ci3, ci4, ci5, di3, di4, di5, di2, cr2, cr3, cr5, cr4, ti2, ti3, ti4, ti5, dr3, dr4,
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
} /* extern "C++" */

extern "C++"
{
namespace {
/*
  Real radix-8 passes, forward and backward, only for ido == 1.

  rffti1_ps puts a factor 8 only last, in place of the lone 2 and a 4.
  That factor's pass is the first of rfftf1_ps and the last of rfftb1_ps,
  where ido == 1, so it takes no twiddles: one pass fewer over the data,
  and the radix-2 pass that goes away is the one with the largest ido,
  with twiddles. For each k, the 8 legs are the real vectors cc[k + j*l1]
  (forward input, backward output), and the half-complex block
  X0, Re X1, Im X1, Re X2, Im X2, Re X3, Im X3, X4 at 8*k (forward
  output, backward input), as radf4_ps lays out X0, Re X1, Im X1, X2.

  A template of the layout L, as Real2. The backward pass writes 8 output
  streams (6 with radix 6), l1 vectors apart, which it prefetches on x86 as
  passf8_ps does (see PF_PREFETCH): bodyb is its loop, radb8<F> the kernels
  with the flags F, and callb() picks one. The forward pass writes a single
  stream, 8 (6) vectors per k, and reads the 8 (6), which the hardware
  prefetchers follow, so radf8 is its only kernel, without flags, and a
  pass calls it directly.
*/
template <class L> struct Real8
{
  using Vec    = typename L::Vec;
  using Scalar = typename L::Scalar;
  /* the type of the kernels radf8 and radb8<F> */
  using Kernel = void(int l1, const Vec* cc, Vec* ch);

  static NEVER_INLINE(void) radf8(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    static const Scalar minus_hsqt2 = (Scalar) -M_SQRT1_2; /* -sin(pi/4) = -1/sqrt(2) */
    const Vec* RESTRICT cc_end      = cc + l1;
    while (cc < cc_end) {
      const Vec x0 = cc[0], x1 = cc[1 * l1], x2 = cc[2 * l1], x3 = cc[3 * l1];
      const Vec x4 = cc[4 * l1], x5 = cc[5 * l1], x6 = cc[6 * l1], x7 = cc[7 * l1];
      /* the even outputs are the DFT-4 of the sums at stride 4 */
      const Vec a0 = VADD(x0, x4), a1 = VADD(x1, x5), a2 = VADD(x2, x6), a3 = VADD(x3, x7);
      /* the odd ones that of the differences times W8^j */
      const Vec b0 = VSUB(x0, x4), b1 = VSUB(x1, x5), b2 = VSUB(x2, x6), b3 = VSUB(x3, x7);
      const Vec s02 = VADD(a0, a2), s13 = VADD(a1, a3);
      const Vec t1  = SVMUL(minus_hsqt2, VSUB(b3, b1));
      const Vec t2  = SVMUL(minus_hsqt2, VADD(b1, b3));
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
      const Vec x0 = cc[0], r1 = cc[1], i1 = cc[2], r2 = cc[3];
      const Vec i2 = cc[4], r3 = cc[5], i3 = cc[6], x4 = cc[7];
      /* x_j = e_j + o_j, x_{j+4} = e_j - o_j: e_j from X0, X2, X4 and
         o_j from X1, X3 */
      const Vec s = VADD(x0, x4), d = VSUB(x0, x4);
      const Vec r2x2 = SVMUL(two, r2), i2x2 = SVMUL(two, i2);
      const Vec e0 = VADD(s, r2x2), e2 = VSUB(s, r2x2);
      const Vec e1 = VSUB(d, i2x2), e3 = VADD(d, i2x2);
      const Vec p = VSUB(r1, r3), q = VADD(i1, i3);
      const Vec o0  = SVMUL(two, VADD(r1, r3));
      const Vec o2  = SVMUL(two, VSUB(i3, i1));
      const Vec o1  = SVMUL(sqrt2, VSUB(p, q));
      const Vec o3  = SVMUL(sqrt2, VADD(p, q)); /* minus o_3 */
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

  /* radb8<PF_ALL> if pf has PF_ALL and the backend prefetches, else
     radb8<0> */
  static ALWAYS_INLINE(void) callb([[maybe_unused]] int pf, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch)
  {
    if constexpr (L::Backend::prefetch) {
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
  using Vec    = typename L::Vec;
  using Scalar = typename L::Scalar;
  /* the type of the kernels radf6 and radb6<F> */
  using Kernel = void(int l1, const Vec* cc, Vec* ch);

  static NEVER_INLINE(void) radf6(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    static const Scalar taur   = (Scalar) -0.5;                   /* cos(2*pi/3) */
    static const Scalar taui   = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    const Vec* RESTRICT cc_end = cc + l1;
    while (cc < cc_end) {
      const Vec x0 = cc[0], x1 = cc[1 * l1], x2 = cc[2 * l1];
      const Vec x3 = cc[3 * l1], x4 = cc[4 * l1], x5 = cc[5 * l1];
      /* the 2-point DFTs, in Good-Thomas order */
      const Vec u0 = VADD(x0, x3), u1 = VADD(x2, x5), u2 = VADD(x4, x1);
      const Vec v0 = VSUB(x0, x3), v1 = VSUB(x2, x5), v2 = VSUB(x4, x1);
      /* the 3-point DFTs: of u into X0, X4 = conj(X2); of v into X3, X1 */
      const Vec su = VADD(u1, u2), sv = VADD(v1, v2);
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
      const Vec x0 = cc[0], r1 = cc[1], i1 = cc[2];
      const Vec r2 = cc[3], i2 = cc[4], x3 = cc[5];
      /* the inverse 3-point DFTs, of X0, X4, X2 into u and of X3, X1, X5
         into v, then the 2-point ones into the legs in Good-Thomas order */
      const Vec u0 = SVMADD(two, r2, x0), a = VSUB(x0, r2), b = SVMUL(sqrt3, i2);
      const Vec v0 = SVMADD(two, r1, x3), c = VSUB(x3, r1), d = SVMUL(sqrt3, i1);
      const Vec u1 = VADD(a, b), u2 = VSUB(a, b);
      const Vec v1 = VSUB(c, d), v2 = VADD(c, d);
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

  /* radb6<PF_ALL> if pf has PF_ALL and the backend prefetches, else
     radb6<0> */
  static ALWAYS_INLINE(void) callb([[maybe_unused]] int pf, int l1, const Vec* RESTRICT cc,
                                   Vec* RESTRICT ch)
  {
    if constexpr (L::Backend::prefetch) {
      if (pf & PF_ALL) radb6<PF_ALL>(l1, cc, ch);
      else radb6<0>(l1, cc, ch);
    } else {
      radb6<0>(l1, cc, ch);
    }
  }
};
} /* namespace */
} /* extern "C++" */
