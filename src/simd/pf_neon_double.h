/*
   Copyright (c) 2020  Dario Mambro ( dario.mambro@gmail.com )
*/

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

#ifndef PF_NEON_DBL_H
#define PF_NEON_DBL_H

/* NEON of 64-bit Arm, double, 4 lanes in two registers: the operations as
   pf_ops.h describes them */
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && \
    ((defined(__ARM_NEON) && (defined(__aarch64__) || defined(__arm64__))) || defined(_M_ARM64))
#  include "pf_may_alias.h"
#  include <arm_neon.h>
namespace {
struct NeonF64x4
{
  using Scalar = double;
  struct PF_MAY_ALIAS Vec
  {
    float64x2_t lo, hi;
  };

  /* the arithmetic of one half: see PF_ARITHMETIC_HALVES */
  static ALWAYS_INLINE(float64x2_t) half_set1(Scalar s) { return vdupq_n_f64(s); }
  static ALWAYS_INLINE(float64x2_t) half_add(float64x2_t a, float64x2_t b)
  {
    return vaddq_f64(a, b);
  }
  static ALWAYS_INLINE(float64x2_t) half_sub(float64x2_t a, float64x2_t b)
  {
    return vsubq_f64(a, b);
  }
  static ALWAYS_INLINE(float64x2_t) half_mul(float64x2_t a, float64x2_t b)
  {
    return vmulq_f64(a, b);
  }
  static ALWAYS_INLINE(float64x2_t) half_madd(float64x2_t a, float64x2_t b, float64x2_t c)
  {
    return vfmaq_f64(c, a, b);
  }
  static ALWAYS_INLINE(float64x2_t) half_nmadd(float64x2_t a, float64x2_t b, float64x2_t c)
  {
    return vfmsq_f64(c, a, b);
  }
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return {vld1q_f64(p), vld1q_f64(p + 2)}; }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return load(p); }
  static ALWAYS_INLINE(bool) aligned(const void* p) { return ((uintptr_t) p & 0xF) == 0; }

  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const Vec l = {vtrn1q_f64(a.lo, b.lo), vtrn2q_f64(a.lo, b.lo)};
    hi          = {vtrn1q_f64(a.hi, b.hi), vtrn2q_f64(a.hi, b.hi)};
    lo          = l;
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    const Vec e = {vtrn1q_f64(a.lo, a.hi), vtrn1q_f64(b.lo, b.hi)};
    odd         = {vtrn2q_f64(a.lo, a.hi), vtrn2q_f64(b.lo, b.hi)};
    even        = e;
  }
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    const float64x2_t t0lo = vtrn1q_f64(r0.lo, r1.lo), t2lo = vtrn2q_f64(r0.lo, r1.lo);
    const float64x2_t t0hi = vtrn1q_f64(r0.hi, r1.hi), t2hi = vtrn2q_f64(r0.hi, r1.hi);
    const float64x2_t t1lo = vtrn1q_f64(r2.lo, r3.lo), t3lo = vtrn2q_f64(r2.lo, r3.lo);
    const float64x2_t t1hi = vtrn1q_f64(r2.hi, r3.hi), t3hi = vtrn2q_f64(r2.hi, r3.hi);
    r0 = {t0lo, t1lo};
    r1 = {t2lo, t3lo};
    r2 = {t0hi, t1hi};
    r3 = {t2hi, t3hi};
  }

  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return {b.lo, a.hi}; }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s)
  {
    return {vsetq_lane_f64(s, a.lo, 0), a.hi};
  }
  static ALWAYS_INLINE(Vec) reverse(Vec a)
  {
    return {vextq_f64(a.hi, a.hi, 1), vextq_f64(a.lo, a.lo, 1)};
  }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a) { return {a.hi, a.lo}; }
};
} /* namespace */
#  define PF_OPS NeonF64x4
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_HALVES
using v4sf = NeonF64x4::Vec;

#  define SIMD_SZ 4

/* in the unnamed namespace in every file, not only where PF_LOCAL_TYPES_BEGIN
   opens it: the type of v is in one */
namespace {
typedef union PF_MAY_ALIAS v4sf_union {
  v4sf   v;
  double f[SIMD_SZ];
} v4sf_union;
} /* namespace */

#  define VARCH "NEON"
#  define VREQUIRES_ALIGN 0

#endif

#endif /* PF_NEON_DBL_H */
