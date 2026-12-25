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

#ifndef PF_SSE2_DBL_H
#define PF_SSE2_DBL_H

/* SSE2, double, 4 lanes in two registers: the operations as pf_ops.h
   describes them */
#include "pf_fma_x86.h" /* PFFFT_X86_HAVE_SSE2 */
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(PFFFT_X86_HAVE_SSE2)
#  include "pf_may_alias.h"
#  include <emmintrin.h>
namespace {
struct Sse2F64x4
{
  static constexpr int  lanes          = 4;
  static constexpr bool requires_align = true;

  using Scalar = double;
  struct PF_MAY_ALIAS Vec
  {
    __m128d lo, hi;
  };
  using Reg = Vec;
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };
  static constexpr int stack_align = alignof(Vec);

  /* The vectors by value: by reference, with their halves loaded one by one,
     Clang's loops of the real radix 3 and 5 are up to 40% longer. */
  static ALWAYS_INLINE(Vec) zero() { return {_mm_setzero_pd(), _mm_setzero_pd()}; }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return {_mm_set1_pd(s), _mm_set1_pd(s)}; }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b)
  {
    return {_mm_add_pd(a.lo, b.lo), _mm_add_pd(a.hi, b.hi)};
  }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b)
  {
    return {_mm_sub_pd(a.lo, b.lo), _mm_sub_pd(a.hi, b.hi)};
  }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b)
  {
    return {_mm_mul_pd(a.lo, b.lo), _mm_mul_pd(a.hi, b.hi)};
  }
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return {_mm_load_pd(p), _mm_load_pd(p + 2)}; }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p)
  {
    return {_mm_loadu_pd(p), _mm_loadu_pd(p + 2)};
  }
  static ALWAYS_INLINE(bool) aligned(const void* p) { return ((uintptr_t) p & 0x1F) == 0; }
  static ALWAYS_INLINE(void) prefetch(const void* p) { _mm_prefetch((const char*) p, _MM_HINT_T0); }

  /* The shuffles are _mm_shuffle_pd throughout: with _mm_unpacklo_pd and
     _mm_unpackhi_pd, the same instructions, GCC copies more registers, and
     the loops of split_top<4, 1> are up to 10% longer. */
  static ALWAYS_INLINE(void) interleave2(const Vec& a, const Vec& b, Vec& lo, Vec& hi)
  {
    const __m128d al = a.lo, bl = b.lo, ah = a.hi, bh = b.hi;
    const Vec     l = {_mm_shuffle_pd(al, bl, 0), _mm_shuffle_pd(al, bl, 3)};
    hi              = {_mm_shuffle_pd(ah, bh, 0), _mm_shuffle_pd(ah, bh, 3)};
    lo              = l;
  }
  static ALWAYS_INLINE(void) uninterleave2(const Vec& a, const Vec& b, Vec& even, Vec& odd)
  {
    const __m128d al = a.lo, bl = b.lo, ah = a.hi, bh = b.hi;
    const Vec     e = {_mm_shuffle_pd(al, ah, 0), _mm_shuffle_pd(bl, bh, 0)};
    odd             = {_mm_shuffle_pd(al, ah, 3), _mm_shuffle_pd(bl, bh, 3)};
    even            = e;
  }
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    const Vec t0 = {_mm_shuffle_pd(r0.lo, r1.lo, 0), _mm_shuffle_pd(r0.hi, r1.hi, 0)};
    const Vec t2 = {_mm_shuffle_pd(r0.lo, r1.lo, 3), _mm_shuffle_pd(r0.hi, r1.hi, 3)};
    const Vec t1 = {_mm_shuffle_pd(r2.lo, r3.lo, 0), _mm_shuffle_pd(r2.hi, r3.hi, 0)};
    const Vec t3 = {_mm_shuffle_pd(r2.lo, r3.lo, 3), _mm_shuffle_pd(r2.hi, r3.hi, 3)};
    r0 = {t0.lo, t1.lo};
    r1 = {t2.lo, t3.lo};
    r2 = {t0.hi, t1.hi};
    r3 = {t2.hi, t3.hi};
  }

  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return {b.lo, a.hi}; }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s)
  {
    return {_mm_move_sd(a.lo, _mm_set_sd(s)), a.hi};
  }
  static ALWAYS_INLINE(Vec) reverse(Vec a)
  {
    return {_mm_shuffle_pd(a.hi, a.hi, 1), _mm_shuffle_pd(a.lo, a.lo, 1)};
  }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a) { return {a.hi, a.lo}; }
};
} /* namespace */
#  define PF_OPS Sse2F64x4
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_NO_MADD
/* so that the shuffles load the lower halves of both inputs before the upper */
#  define PF_OPS_SHUFFLES PF_SHUFFLES_DIRECT

#  define SIMD_SZ 4

#  define VARCH "SSE2"

#endif
#endif
