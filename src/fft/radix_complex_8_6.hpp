/* The complex passes of radix 8 and 6: Cplx8 and Cplx6. instances.hpp instantiates their
   four-lane kernels.

   Contract: As for Cplx3 (radix_complex_2_to_5.hpp), but these are always last passes and have
   no twiddles. passb8_il and passb6_il write their output interleaved.

   Needs: the layout (pffft_layout.hpp), the flags and PF_PREFETCH (pass_policy.hpp), the
   operations on two vectors per register and VADD_FSIGN (butterflies.hpp), M_SQRT1_2 (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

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

  factorize_complex puts a factor 8 only last, where its ido is 1 and so
  the ido passed here (idot of cfftf1_ps) is 2: each leg is one complex vector
  and the twiddles are all 1, as in the ido == 2 branch of Cplx4. So
  this pass takes no twiddles, and the strides are constants.
*/
/* The radix-8 [re | im] loop writes 8 output streams l1ido vectors apart.
   Where that is a multiple of the size of one way of the L1 data cache
   (l1_way_bytes), the 8 lines it writes in a step fall into one set, and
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
   2 points more. PFFFT_DISABLE_PREFETCH leaves these prefetches out too
   (prefetch_code). A build that targets Zen keeps them: zen_target is about
   the output prefetches of the other passes, and Zen 4 is where these pay. */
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
        if (prefetch_code && (size_t) l1ido * sizeof(Vec) % Ops::Wide::l1_way_bytes == 0) {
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

  factorize_complex puts a factor 6 only last, in place of the lone 2 and a
  3, so as for passf8 the ido passed here is 2: each leg is one complex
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

  /* a DFT-3 of x0, x1 and x2 (re, im: x0r, x0i, ..), its outputs 0, 1 and 2 stored as the outputs
     m0, m1 and m2 of the pass. With c = x0 + taur*(x1 + x2) and u = taui*(x1 - x2): Y1 = c +
     fsign*j*u, Y2 = c - fsign*j*u */
  template <bool Interleaved>
  static ALWAYS_INLINE(void) dft3(Reg x0r, Reg x0i, Reg x1r, Reg x1i, Reg x2r, Reg x2i,
                                  const Scalar fsign, Vec* RESTRICT ch, int l1ido, const int m0,
                                  const int m1, const int m2)
  {
    static const Scalar taur = (Scalar) -0.5;                   /* cos(2*pi/3) */
    static const Scalar taui = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    const Reg           tr = VADD(x1r, x2r), ti = VADD(x1i, x2i);
    const Reg           cr = SVMADD(taur, tr, x0r), ci = SVMADD(taur, ti, x0i);
    const Reg           ur = SVMUL(taui, VSUB(x1r, x2r)), ui = SVMUL(taui, VSUB(x1i, x2i));
    PASS_ST(m0, VADD(x0r, tr), VADD(x0i, ti));
    PASS_ST(m1, VSUB_FSIGN(cr, ui), VADD_FSIGN(ci, ur));
    PASS_ST(m2, VADD_FSIGN(cr, ui), VSUB_FSIGN(ci, ur));
  }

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
    const int l1ido = 2 * l1;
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

      /* DFT-3 of the sums -> y0, y4, y2 and of the differences -> y3, y1, y5 */
      dft3<Interleaved>(s0r, s0i, s1r, s1i, s2r, s2i, fsign, ch, l1ido, 0, 4, 2);
      dft3<Interleaved>(d0r, d0i, d1r, d1i, d2r, d2i, fsign, ch, l1ido, 3, 1, 5);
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
  /* dft3 on [re | im]: with c and u as there and w = u with its halves swapped,
     c + w = [cr + ui | ci + ur] and c - w = [cr - ui | ci - ur] give Y1 and Y2 */
  template <bool Interleaved>
  static ALWAYS_INLINE(void) dft3_ri(WideVec x0, WideVec x1, WideVec x2, const Scalar fsign,
                                     Vec* RESTRICT ch, int l1ido, const int m0, const int m1,
                                     const int m2)
  {
    static const Scalar taur = (Scalar) -0.5;
    static const Scalar taui = (Scalar) 0.86602540378443864676;
    const WideVec       t = YADD(x1, x2), c = YFMADD(YSPLAT(taur), t, x0),
                        u = YMUL(YSPLAT(taui), YSUB(x1, x2));
    const WideVec       w = YSWAP(u), p = YADD(c, w), q = YSUB(c, w);
    YPASS_ST(m0, YADD(x0, t));
    YPASS_ST(m1, fsign < 0 ? YLOHI(p, q) : YLOHI(q, p));
    YPASS_ST(m2, fsign < 0 ? YLOHI(q, p) : YLOHI(p, q));
  }

  /* body on [re | im], as Cplx8::bfly_ri */
  template <bool Interleaved>
  static ALWAYS_INLINE(void) body_ri(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                     const Scalar fsign, const int pf)
  {
    const int l1ido = 2 * l1;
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
      /* DFT-3 of the sums -> y0, y4, y2 and of the differences -> y3, y1, y5 */
      dft3_ri<Interleaved>(s0, s1, s2, fsign, ch, l1ido, 0, 4, 2);
      dft3_ri<Interleaved>(d0, d1, d2, fsign, ch, l1ido, 3, 1, 5);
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
#undef VADD_FSIGN
#undef VSUB_FSIGN
