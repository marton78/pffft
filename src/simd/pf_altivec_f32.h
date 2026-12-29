
/* Copyright (c) 2013  Julien Pommier ( pommier@modartt.com )

   Redistribution and use of the Software in source and binary forms,
   with or without modification, is permitted provided that the
   following conditions are met:

   - Neither the names of NCAR's Computational and Information Systems
   Laboratory, the University Corporation for Atmospheric Research,
   nor the names of its sponsors or contributors may be used to
   endorse or promote products derived from this Software without
   specific prior written permission.

   - Redistributions of source code must retain the above copyright
   notices, this list of conditions, and the disclaimer below.

   - Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions, and the disclaimer below in the
   documentation and/or other materials provided with the
   distribution.

   THIS SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING, BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE CONTRIBUTORS OR COPYRIGHT
   HOLDERS BE LIABLE FOR ANY CLAIM, INDIRECT, INCIDENTAL, SPECIAL,
   EXEMPLARY, OR CONSEQUENTIAL DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS WITH THE
   SOFTWARE.
*/

#ifndef PF_ALTIVEC_F32_H
#define PF_ALTIVEC_F32_H

#include "../pffft_config.h"
#include "pf_may_alias.h"

/* AltiVec, float, 4 lanes, big- and little-endian, with or without VSX: the
   operations as pf_ops.h describes them */
#if (defined(__ppc__) || defined(__ppc64__) || defined(__powerpc__) || defined(__powerpc64__)) && \
    (defined(__VEC__) || defined(__ALTIVEC__))
#  include <altivec.h>
#  include <cstring>
namespace {
struct AltivecF32x4
{
  static constexpr int lanes = 4;

  using Scalar = float;
  using Vec    = __vector float;
  using Reg    = Vec;
  using Perm   = __vector unsigned char; /* the control of vec_perm */

  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };
  /* vec_ld and vec_st ignore the low four bits of an address */
  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = alignof(Vec);

  static ALWAYS_INLINE(Vec) zero() { return reinterpret_cast<Vec>(vec_splat_u8(0)); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return vec_add(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return vec_sub(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return vec_madd(a, b, zero()); }
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return vec_madd(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return vec_nmsub(a, b, c); }

  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return vec_ld(0, p); }
/* VSX (POWER7 and later, so every ppc64le) loads from any address; there,
   vec_lvsl is deprecated for little endian. AltiVec alone (G4, G5) loads
   aligned vectors only, so an unaligned load is two aligned ones and a
   permute. Its set1 loads the scalar, hence the reference: by value, every
   twiddle would be copied to the stack first. */
#  if defined(__VSX__)
  static ALWAYS_INLINE(Vec) set1(const Scalar& s) { return vec_splats(s); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return vec_xl(0, p); }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { vec_xst(v, 0, p); }
  static ALWAYS_INLINE(Vec) div(Vec a, Vec b) { return vec_div(a, b); }
  static ALWAYS_INLINE(Vec) sqrt(Vec a) { return vec_sqrt(a); }
#  else
  static ALWAYS_INLINE(Vec) set1(const Scalar& s)
  {
    const Vec v = vec_lde(0, &s);
    return vec_splat(vec_perm(v, v, vec_lvsl(0, &s)), 0);
  }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p)
  {
    return vec_perm(vec_ld(0, p), vec_ld(15, p), vec_lvsl(0, p));
  }
  /* AltiVec has no unaligned store (vec_st ignores the low bits of the
     address), no vector division and no square root, only estimates of the
     reciprocal (vec_re) and of the reciprocal square root (vec_rsqrte) of
     about 12 bits. Two Newton steps each give nearly float precision. sqrt
     needs a > 0: at 0 the estimate is infinite and the result NaN. */
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { memcpy(p, &v, sizeof v); }
  static ALWAYS_INLINE(Vec) div(Vec a, Vec b)
  {
    const Vec one = vec_splats(1.0f);
    Vec       r   = vec_re(b);
    r             = vec_madd(r, vec_nmsub(b, r, one), r);
    r             = vec_madd(r, vec_nmsub(b, r, one), r);
    return mul(a, r);
  }
  static ALWAYS_INLINE(Vec) sqrt(Vec a)
  {
    const Vec half = vec_splats(0.5f), one = vec_splats(1.0f);
    Vec       e = vec_rsqrte(a);
    e           = vec_madd(mul(e, half), vec_nmsub(a, mul(e, e), one), e);
    e           = vec_madd(mul(e, half), vec_nmsub(a, mul(e, e), one), e);
    return mul(a, e);
  }
#  endif

  /* The lanes I, J, K and L of a and b: 0 to 3 are the lanes of a, 4 to 7 the
     lanes of b. vec_perm counts in bytes. */
  template <int I, int J, int K, int L>
  static ALWAYS_INLINE(Vec) permute(Vec a, Vec b)
  {
    return vec_perm(a, b,
                    Perm{4 * I, 4 * I + 1, 4 * I + 2, 4 * I + 3, 4 * J, 4 * J + 1, 4 * J + 2, 4 * J + 3,
                         4 * K, 4 * K + 1, 4 * K + 2, 4 * K + 3, 4 * L, 4 * L + 1, 4 * L + 2, 4 * L + 3});
  }

  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const Vec l = vec_mergeh(a, b);
    hi          = vec_mergel(a, b);
    lo          = l;
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    const Vec e = permute<0, 2, 4, 6>(a, b);
    odd         = permute<1, 3, 5, 7>(a, b);
    even        = e;
  }
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    const Vec t0 = vec_mergeh(r0, r2);
    const Vec t1 = vec_mergel(r0, r2);
    const Vec t2 = vec_mergeh(r1, r3);
    const Vec t3 = vec_mergel(r1, r3);
    r0           = vec_mergeh(t0, t2);
    r1           = vec_mergel(t0, t2);
    r2           = vec_mergeh(t1, t3);
    r3           = vec_mergel(t1, t3);
  }

  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return permute<4, 5, 2, 3>(a, b); }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s) { return vec_insert(s, a, 0); }
  static ALWAYS_INLINE(Vec) reverse(Vec a) { return permute<3, 2, 1, 0>(a, a); }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a) { return permute<2, 3, 0, 1>(a, a); }
};
} /* namespace */
#  define PF_OPS AltivecF32x4

#  define SIMD_SZ 4

#  define VARCH "ALTIVEC"

#endif

#endif /* PF_ALTIVEC_F32_H */
