/* The complex passes of radix 8 and 6: CplxPass<L, 8> and CplxPass<L, 6>.

   Contract: As for CplxPass<L, 3> (radix_complex_2_to_5.hpp), but these are always last passes and
   have no twiddles. passb8_il and passb6_il write their output interleaved.

   Needs: the layout (pffft_layout.hpp), CplxPass (radix.hpp), the flags and the prefetches
   (pass_policy.hpp), the operations of the butterflies (butterflies.hpp), M_SQRT1_2 (sizes.hpp).

   License: see pffft_priv_impl.hpp. */

/*
  The radix-8 DFT with the sign Sign, -1 forward and +1 backward, as two radix-4 DFTs:
    even outputs from DFT-4 of (x0+x4, x1+x5, x2+x6, x3+x7)
    odd  outputs from DFT-4 of (x0-x4, x1-x5, x2-x6, x3-x7)*W8^k

  factorize_complex puts a factor 8 only last, where its ido is 1 and so
  the ido passed here (idot of cfftf1_ps) is 2: each row is one complex vector
  and the twiddles are all 1, as in the ido == 2 branch of radix 4. So
  this pass takes no twiddles, and the strides are constants.
*/
/* The radix-8 [re | im] loop writes 8 output streams l1ido vectors apart.
   Where that is a multiple of the size of one way of the L1 data cache
   (l1_way_bytes), the 8 lines it writes in a step fall into one set, and
   with the line it reads they are more than the 8 ways of the L1 of AMD
   Zen 3 and Zen 4 hold. Against the four-lane loop there, the transforms
   whose last pass this is (N = 8192, 32768, 40960, 131072, 163840, 524288,
   655360, 2097152, 2621440) were 1.5 to 5% slower on an EPYC 9V74 (Zen 4)
   with gcc, clang and clang-cl, and an EPYC 7763 (Zen 3) gained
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
namespace {
/*
  The complex radix-8 pass (above), a template of the layout L, as CplxPass<L, 3>:
  body is its loop, passf8<F> the out-of-line kernels with the flags F, and
  call() picks one. Sign is a template parameter of body, so each multiply by W8^1 or
  W8^3 takes 2 vector multiplies instead of 4. With Interleaved, body stores
  the outputs interleaved (store_element), for passb8_il.
*/
template <class L> struct CplxPass<L, 8>
{
  using Ops     = typename L::Ops;
  using Vec     = typename L::Vec;
  using Reg     = typename L::Reg;
  using Scalar  = typename L::Scalar;
  using Wide    = typename L::Wide;
  using WideVec = typename L::WideVec;

  /* With eight lanes (whose backends have FMA) the K8 products are fused
     into the additions of Step 4, as in DFT8_FWD: one rounding fewer per odd
     output, which keeps double precision as accurate as four lanes at the
     powers of 4, where eight lanes take a radix-8 pass and four lanes none. */
  static constexpr bool fused = L::lanes == 8;

  template <int F, int Sign, bool Interleaved>
  static ALWAYS_INLINE(void) body(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    const int l1ido = 2 * l1;
    if constexpr ((F & PF_RI8) != 0) {
      if (prefetch_code && (size_t) l1ido * sizeof(Vec) % Wide::l1_way_bytes == 0) {
        for (int k = 0; k < l1ido; k += 2, cc += 16, ch += 2) {
          if (F & PF_ALL) prefetch_rows<L, 8>(ch, l1ido);
          prefetch_rows_to_write<L, 8>(ch + 4, l1ido);
          bfly_ri<Sign, Interleaved>(cc, ch, l1ido);
        }
        return;
      }
      for (int k = 0; k < l1ido; k += 2, cc += 16, ch += 2) {
        if (F & PF_ALL) prefetch_rows<L, 8>(ch, l1ido);
        bfly_ri<Sign, Interleaved>(cc, ch, l1ido);
      }
      return;
    }
    static const Scalar           K8  = (Scalar) M_SQRT1_2; /* cos(pi/4) = sin(pi/4) = 1/sqrt(2) */
    [[maybe_unused]] const Scalar nK8 = -K8;
    for (int k = 0; k < l1ido; k += 2, cc += 16, ch += 2) {
      if (F & PF_ALL) prefetch_rows<L, 8>(ch, l1ido);
      /* Load 8 inputs: cc[2*j] = real part of row j, cc[2*j + 1] = imaginary part */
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
      /* d1 *= W8^1 = K8*(1 + Sign*j) */
      /* d2 *= W8^2 = Sign*j: in Step 4 */
      /* d3 *= W8^3 = K8*(-1 + Sign*j) */
      Reg e1r = sub_signed<L, Sign>(d1r, d1i), e1i = add_signed<L, Sign>(d1i, d1r);
      Reg e3r = add_signed<L, Sign>(d3r, d3i), e3i = sub_signed<L, Sign>(d3i, d3r);
      if constexpr (!fused) { /* with fused, Step 4 multiplies */
        e1r = VMUL(LD_PS1(K8), e1r);
        e1i = VMUL(LD_PS1(K8), e1i);
        e3r = VMUL(LD_PS1(nK8), e3r);
        e3i = VMUL(LD_PS1(nK8), e3i);
      }

      /* Step 3: DFT-4 on sums -> even outputs (0,2,4,6) */
      {
        const Reg t1r = VSUB(s0r, s2r), t1i = VSUB(s0i, s2i);
        const Reg t2r = VADD(s0r, s2r), t2i = VADD(s0i, s2i);
        const Reg t4i = VSUB(s1r, s3r); /* times Sign below */
        const Reg t4r = VSUB(s3i, s1i);
        const Reg t3r = VADD(s1r, s3r), t3i = VADD(s1i, s3i);

        store_element<L, Interleaved>(ch, 0, VADD(t2r, t3r), VADD(t2i, t3i));
        store_element<L, Interleaved>(ch, 2 * l1ido, add_signed<L, Sign>(t1r, t4r),
                                      add_signed<L, Sign>(t1i, t4i));
        store_element<L, Interleaved>(ch, 4 * l1ido, VSUB(t2r, t3r), VSUB(t2i, t3i));
        store_element<L, Interleaved>(ch, 6 * l1ido, sub_signed<L, Sign>(t1r, t4r),
                                      sub_signed<L, Sign>(t1i, t4i));
      }

      /* Step 4: DFT-4 on diffs -> odd outputs (1,3,5,7) */
      {
        /* d2 times Sign*j: d2r' = -Sign*d2i, d2i' = Sign*d2r */
        const Reg t1r = add_signed<L, Sign>(d0r, d2i), t1i = sub_signed<L, Sign>(d0i, d2r);
        const Reg t2r = sub_signed<L, Sign>(d0r, d2i), t2i = add_signed<L, Sign>(d0i, d2r);
        if constexpr (fused) {
          /* the K8 of e1 and the -K8 of e3, left out in Step 2 */
          const Reg k_ = LD_PS1(K8);
          const Reg er = VSUB(e1r, e3r), ei = VSUB(e1i, e3i); /* t3 = K8*e */
          const Reg ar = VADD(e1r, e3r), ai = VADD(e1i, e3i); /* t4 = K8*(-ai, ar) */
          store_element<L, Interleaved>(ch, l1ido, VMADD(er, k_, t2r), VMADD(ei, k_, t2i));
          store_element<L, Interleaved>(ch, 5 * l1ido, VNMADD(er, k_, t2r), VNMADD(ei, k_, t2i));
          if constexpr (Sign < 0) {
            store_element<L, Interleaved>(ch, 3 * l1ido, VMADD(ai, k_, t1r), VNMADD(ar, k_, t1i));
            store_element<L, Interleaved>(ch, 7 * l1ido, VNMADD(ai, k_, t1r), VMADD(ar, k_, t1i));
          } else {
            store_element<L, Interleaved>(ch, 3 * l1ido, VNMADD(ai, k_, t1r), VMADD(ar, k_, t1i));
            store_element<L, Interleaved>(ch, 7 * l1ido, VMADD(ai, k_, t1r), VNMADD(ar, k_, t1i));
          }
        } else {
          const Reg t4i = VSUB(e1r, e3r); /* times Sign below */
          const Reg t4r = VSUB(e3i, e1i);
          const Reg t3r = VADD(e1r, e3r), t3i = VADD(e1i, e3i);

          store_element<L, Interleaved>(ch, l1ido, VADD(t2r, t3r), VADD(t2i, t3i));
          store_element<L, Interleaved>(ch, 3 * l1ido, add_signed<L, Sign>(t1r, t4r),
                                        add_signed<L, Sign>(t1i, t4i));
          store_element<L, Interleaved>(ch, 5 * l1ido, VSUB(t2r, t3r), VSUB(t2i, t3i));
          store_element<L, Interleaved>(ch, 7 * l1ido, sub_signed<L, Sign>(t1r, t4r),
                                        sub_signed<L, Sign>(t1i, t4i));
        }
      }
    }
  }

  template <int F>
  static NEVER_INLINE(void) passf8(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, Scalar fsign)
  {
    if (fsign < 0) {
      body<F, -1, false>(l1, cc, ch);
    } else {
      body<F, +1, false>(l1, cc, ch);
    }
  }

  /* the backward pass with its output interleaved, as CplxPass<L, 4>::passb4_il */
  static NEVER_INLINE(void) passb8_il(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, int pf)
  {
    with_flags<L, 0, PF_RI8 | PF_ALL>(
        pf, [&](auto flags) ALWAYS_INLINE_LAMBDA { body<flags, +1, true>(l1, cc, ch); });
  }

  /* the kernel for the flags pf of the pass */
  static ALWAYS_INLINE(void) call(int pf, [[maybe_unused]] int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* /* wa */, Scalar fsign)
  {
    assert(ido == 2);
    with_flags<L, 0, PF_RI8 | PF_ALL>(
        pf, [&](auto flags) ALWAYS_INLINE_LAMBDA { passf8<flags>(l1, cc, ch, fsign); });
  }

  /* the kernel of the last pass with its output interleaved */
  static ALWAYS_INLINE(void) backward_il(int pf, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    passb8_il(l1, cc, ch, pf);
  }

private:
  /* one step of the [re | im] loops (see L::wide): each element in one
     register, the same operations per element. A pair of results with
     opposite signs, such as K8*(a + b) and K8*(b - a), takes one half of
     the sum and one of the difference of the element and its halves swapped
     (Wide::lohi). */
  template <int Sign, bool Interleaved>
  static ALWAYS_INLINE(void) bfly_ri(const Vec* RESTRICT cc, Vec* RESTRICT ch, int l1ido)
  {
    static const Scalar K8  = (Scalar) M_SQRT1_2;
    const WideVec       yK8 = Wide::set1(K8), ynK8 = Wide::set1(-K8);
    const WideVec       x0 = Wide::load(cc), x1 = Wide::load(cc + 2), x2 = Wide::load(cc + 4),
                        x3 = Wide::load(cc + 6);
    const WideVec       x4 = Wide::load(cc + 8), x5 = Wide::load(cc + 10), x6 = Wide::load(cc + 12),
                        x7 = Wide::load(cc + 14);
    const WideVec       s0 = Wide::add(x0, x4), s1 = Wide::add(x1, x5), s2 = Wide::add(x2, x6),
                        s3 = Wide::add(x3, x7);
    WideVec             d0 = Wide::sub(x0, x4), d1 = Wide::sub(x1, x5), d2 = Wide::sub(x2, x6),
                        d3 = Wide::sub(x3, x7);
    { /* d1 = [a | b] times W8^1: K8*[a + b | b - a] (Sign -1), K8*[a - b | b + a] */
      const WideVec w = Wide::swap(d1), p = Wide::add(d1, w), q = Wide::sub(d1, w);
      d1 = Wide::mul(yK8, Sign < 0 ? Wide::lohi(p, q) : Wide::lohi(q, p));
    }
    { /* d3 times W8^3: -K8*[a - b | b + a] (Sign -1), -K8*[a + b | b - a] */
      const WideVec w = Wide::swap(d3), p = Wide::add(d3, w), q = Wide::sub(d3, w);
      d3 = Wide::mul(ynK8, Sign < 0 ? Wide::lohi(q, p) : Wide::lohi(p, q));
    }
    { /* DFT-4 of the sums -> outputs 0, 2, 4, 6 */
      const WideVec t1 = Wide::sub(s0, s2), t2 = Wide::add(s0, s2), t3 = Wide::add(s1, s3),
                    t4 = wide_sub_times_i<L>(s1, s3);
      wide_store_element<L, Interleaved>(ch, 0, Wide::add(t2, t3));
      wide_store_element<L, Interleaved>(ch, 2 * l1ido, wide_add_signed<L, Sign>(t1, t4));
      wide_store_element<L, Interleaved>(ch, 4 * l1ido, Wide::sub(t2, t3));
      wide_store_element<L, Interleaved>(ch, 6 * l1ido, wide_sub_signed<L, Sign>(t1, t4));
    }
    { /* DFT-4 of the differences -> 1, 3, 5, 7; d2 times Sign*i:
         d0 + w = [d0r + d2i | d0i + d2r], d0 - w = [d0r - d2i | d0i - d2r] */
      const WideVec w = Wide::swap(d2), p = Wide::add(d0, w), q = Wide::sub(d0, w);
      const WideVec t1 = Sign < 0 ? Wide::lohi(q, p) : Wide::lohi(p, q);
      const WideVec t2 = Sign < 0 ? Wide::lohi(p, q) : Wide::lohi(q, p);
      const WideVec t3 = Wide::add(d1, d3), t4 = wide_sub_times_i<L>(d1, d3);
      wide_store_element<L, Interleaved>(ch, l1ido, Wide::add(t2, t3));
      wide_store_element<L, Interleaved>(ch, 3 * l1ido, wide_add_signed<L, Sign>(t1, t4));
      wide_store_element<L, Interleaved>(ch, 5 * l1ido, Wide::sub(t2, t3));
      wide_store_element<L, Interleaved>(ch, 7 * l1ido, wide_sub_signed<L, Sign>(t1, t4));
    }
  }
};

/*
  The complex radix-6 pass with the sign Sign, -1 forward and +1 backward.

  factorize_complex puts a factor 6 only last, in place of the lone 2 and a
  3, so as for passf8 the ido passed here is 2: each row is one complex
  vector, and no twiddles. As 2 and 3 are coprime, the 6-point DFT needs
  no twiddles inside either (Good-Thomas): with the input index
  n = 3*n1 + 2*n2 mod 6 and the output index m = m1 mod 2, m = m2 mod 3,
  w6^(n*m) = (-1)^(n1*m1) * w3^(n2*m2). So a DFT-2 of each pair (x0, x3),
  (x2, x5), (x4, x1) (n1 = 0, 1 for n2 = 0, 1, 2), then a DFT-3 of the
  sums (m1 = 0) gives y0, y4, y2 and one of the differences (m1 = 1)
  y3, y1, y5 (m2 = 0, 1, 2). That is 32 vector adds, 4 multiply-adds and
  4 multiplies per k, for 6 inputs; passf8 takes 52 adds and 4
  multiplies for its 8.

  A template of the layout L, as CplxPass<L, 8>.
*/
template <class L> struct CplxPass<L, 6>
{
  using Ops     = typename L::Ops;
  using Vec     = typename L::Vec;
  using Reg     = typename L::Reg;
  using Scalar  = typename L::Scalar;
  using Wide    = typename L::Wide;
  using WideVec = typename L::WideVec;

  /* a DFT-3 of x0, x1 and x2 (re, im: x0r, x0i, ..), its outputs 0, 1 and 2 stored as the outputs
     m0, m1 and m2 of the pass. With c = x0 + taur*(x1 + x2) and u = taui*(x1 - x2):
       Y1 = c + Sign*j*u,  Y2 = c - Sign*j*u */
  template <int Sign, bool Interleaved>
  static ALWAYS_INLINE(void) dft3(Reg x0r, Reg x0i, Reg x1r, Reg x1i, Reg x2r, Reg x2i,
                                  Vec* RESTRICT ch, int l1ido, const int m0, const int m1,
                                  const int m2)
  {
    static const Scalar taur = (Scalar) -0.5;                   /* cos(2*pi/3) */
    static const Scalar taui = (Scalar) 0.86602540378443864676; /* sin(2*pi/3) = sqrt(3)/2 */
    const Reg           tr = VADD(x1r, x2r), ti = VADD(x1i, x2i);
    const Reg           cr = SVMADD(taur, tr, x0r), ci = SVMADD(taur, ti, x0i);
    const Reg           ur = SVMUL(taui, VSUB(x1r, x2r)), ui = SVMUL(taui, VSUB(x1i, x2i));
    store_element<L, Interleaved>(ch, m0 * l1ido, VADD(x0r, tr), VADD(x0i, ti));
    store_element<L, Interleaved>(ch, m1 * l1ido, sub_signed<L, Sign>(cr, ui),
                                  add_signed<L, Sign>(ci, ur));
    store_element<L, Interleaved>(ch, m2 * l1ido, add_signed<L, Sign>(cr, ui),
                                  sub_signed<L, Sign>(ci, ur));
  }

  template <int F, int Sign, bool Interleaved>
  static ALWAYS_INLINE(void) body(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    if constexpr ((F & PF_RI6) != 0) {
      body_ri<F, Sign, Interleaved>(l1, cc, ch);
      return;
    }
    const int l1ido = 2 * l1;
    for (int k = 0; k < l1ido; k += 2, cc += 12, ch += 2) {
      if (F & PF_ALL) prefetch_rows<L, 6>(ch, l1ido);
      /* Load 6 inputs: cc[2*j] = real part of row j, cc[2*j + 1] = imaginary part */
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
      dft3<Sign, Interleaved>(s0r, s0i, s1r, s1i, s2r, s2i, ch, l1ido, 0, 4, 2);
      dft3<Sign, Interleaved>(d0r, d0i, d1r, d1i, d2r, d2i, ch, l1ido, 3, 1, 5);
    }
  }

  template <int F>
  static NEVER_INLINE(void) passf6(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, Scalar fsign)
  {
    if (fsign < 0) {
      body<F, -1, false>(l1, cc, ch);
    } else {
      body<F, +1, false>(l1, cc, ch);
    }
  }

  /* the backward pass with its output interleaved, as CplxPass<L, 4>::passb4_il */
  static NEVER_INLINE(void) passb6_il(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, int pf)
  {
    with_flags<L, 0, PF_RI6 | PF_ALL>(
        pf, [&](auto flags) ALWAYS_INLINE_LAMBDA { body<flags, +1, true>(l1, cc, ch); });
  }

  /* the kernel for the flags pf of the pass */
  static ALWAYS_INLINE(void) call(int pf, [[maybe_unused]] int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* /* wa */, Scalar fsign)
  {
    assert(ido == 2);
    with_flags<L, 0, PF_RI6 | PF_ALL>(
        pf, [&](auto flags) ALWAYS_INLINE_LAMBDA { passf6<flags>(l1, cc, ch, fsign); });
  }

  /* the kernel of the last pass with its output interleaved */
  static ALWAYS_INLINE(void) backward_il(int pf, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    passb6_il(l1, cc, ch, pf);
  }

private:
  /* dft3 on [re | im]: with c and u as there and w = u with its halves swapped,
     c + w = [cr + ui | ci + ur] and c - w = [cr - ui | ci - ur] give Y1 and Y2 */
  template <int Sign, bool Interleaved>
  static ALWAYS_INLINE(void) dft3_ri(WideVec x0, WideVec x1, WideVec x2, Vec* RESTRICT ch,
                                     int l1ido, const int m0, const int m1, const int m2)
  {
    static const Scalar taur = (Scalar) -0.5;
    static const Scalar taui = (Scalar) 0.86602540378443864676;
    const WideVec       t = Wide::add(x1, x2), c = Wide::madd(Wide::set1(taur), t, x0),
                        u = Wide::mul(Wide::set1(taui), Wide::sub(x1, x2));
    const WideVec       w = Wide::swap(u), p = Wide::add(c, w), q = Wide::sub(c, w);
    wide_store_element<L, Interleaved>(ch, m0 * l1ido, Wide::add(x0, t));
    wide_store_element<L, Interleaved>(ch, m1 * l1ido,
                                       Sign < 0 ? Wide::lohi(p, q) : Wide::lohi(q, p));
    wide_store_element<L, Interleaved>(ch, m2 * l1ido,
                                       Sign < 0 ? Wide::lohi(q, p) : Wide::lohi(p, q));
  }

  /* body on [re | im], as CplxPass<L, 8>::bfly_ri */
  template <int F, int Sign, bool Interleaved>
  static ALWAYS_INLINE(void) body_ri(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    const int l1ido = 2 * l1;
    for (int k = 0; k < l1ido; k += 2, cc += 12, ch += 2) {
      if (F & PF_ALL) prefetch_rows<L, 6>(ch, l1ido);
      const WideVec x0 = Wide::load(cc), x1 = Wide::load(cc + 2), x2 = Wide::load(cc + 4);
      const WideVec x3 = Wide::load(cc + 6), x4 = Wide::load(cc + 8), x5 = Wide::load(cc + 10);
      const WideVec s0 = Wide::add(x0, x3), s1 = Wide::add(x2, x5), s2 = Wide::add(x4, x1);
      const WideVec d0 = Wide::sub(x0, x3), d1 = Wide::sub(x2, x5), d2 = Wide::sub(x4, x1);
      /* DFT-3 of the sums -> y0, y4, y2 and of the differences -> y3, y1, y5 */
      dft3_ri<Sign, Interleaved>(s0, s1, s2, ch, l1ido, 0, 4, 2);
      dft3_ri<Sign, Interleaved>(d0, d1, d2, ch, l1ido, 3, 1, 5);
    }
  }
};
} /* namespace */
