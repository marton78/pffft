// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for float with AltiVec, the vector instructions of PowerPC: four lanes in
one register of 128 bits.

The backend works on big-endian and little-endian CPUs, with or without VSX. VSX is a later
extension of AltiVec. All CPUs from POWER7 on have VSX, and so do all little-endian PowerPC systems
(ppc64le). Older CPUs such as the G4 and G5 have AltiVec alone.

`pf_ops.h` describes the functions and members of the struct. The comments here say only what is
special about AltiVec.
*/

#ifndef PF_ALTIVEC_F32_H
#define PF_ALTIVEC_F32_H

#include "../pffft_config.h"
#include "pf_may_alias.h"

#if (defined(__ppc__) || defined(__ppc64__) || defined(__powerpc__) || defined(__powerpc64__)) && \
    (defined(__VEC__) || defined(__ALTIVEC__))
#  include <altivec.h>
#  include <cstring>
namespace {
/// The operations for four floats in one register.
struct AltivecF32x4
{
  static constexpr int lanes = 4;

  using Scalar = float;
  using Vec    = __vector float;
  using Reg    = Vec;
  using Perm   = __vector unsigned char;  // which bytes vec_perm takes

  /// A vector and its lanes.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  // vec_ld and vec_st ignore the lowest four bits of an address, so an array that is aligned less
  // gives wrong results
  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = alignof(Vec);

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return reinterpret_cast<Vec>(vec_splat_u8(0)); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return vec_add(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return vec_sub(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return vec_madd(a, b, zero()); }
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return vec_madd(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return vec_nmsub(a, b, c); }

  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return vec_ld(0, p); }
// VSX loads vectors from any address. (vec_lvsl, which the code for AltiVec alone uses, is
// deprecated for little-endian CPUs.)
//
// AltiVec alone loads only aligned vectors. So loadu() loads the two aligned vectors around the
// address, and takes the lanes from both. set1() loads the scalar in a similar way, so its
// parameter is a reference: with a value, the compiler would copy each twiddle to the stack first.
#  if defined(__VSX__)
  static ALWAYS_INLINE(Vec) set1(const Scalar& s) { return vec_splats(s); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return vec_xl(0, p); }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { vec_xst(v, 0, p); }
  static ALWAYS_INLINE(Vec) div(Vec a, Vec b) { return vec_div(a, b); }
  static ALWAYS_INLINE(Vec) sqrt(Vec a) { return vec_sqrt(a); }
#  else
  static ALWAYS_INLINE(Vec) set1(const Scalar& s)
  {
#    ifndef __clang__
    // GCC keeps a constant vector in a register for the whole loop. It would repeat the
    // instructions below in each iteration. Clang does not need this line.
    if (__builtin_constant_p(s)) return Vec{s, s, s, s};
#    endif
    const Vec v = vec_lde(0, &s);
    const Vec x = vec_perm(v, v, vec_lvsl(0, &s));
    // vec_splat(x, 0) gives the same vector. But GCC then writes x to the stack and reads it again.
    return permute<0, 0, 0, 0>(x, x);
  }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p)
  {
    return vec_perm(vec_ld(0, p), vec_ld(15, p), vec_lvsl(0, p));
  }
  // AltiVec alone has no store to an unaligned address, no division and no square root. It has only
  // instructions that estimate 1/b (vec_re) and 1/sqrt(a) (vec_rsqrte) to about 12 bits. Two Newton
  // steps give nearly the precision of float (see also `pf_neon_f32.h`).
  //
  // sqrt() needs a > 0: for 0, the estimate is infinite and the result is NaN.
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

  /// Makes a vector from any four lanes of two vectors.
  /// @tparam I, J, K, L  the lanes: 0 to 3 are the lanes of `a`, 4 to 7 the lanes of `b`
  /// @param a, b         the inputs
  /// @returns the lanes I, J, K and L, in this order
  ///
  /// The indices of `vec_perm` count bytes, so each lane takes four of them.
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
}  // namespace
#  define PF_OPS AltivecF32x4

#  define SIMD_SZ 4

#  define VARCH "ALTIVEC"

#endif

#endif  // PF_ALTIVEC_F32_H
