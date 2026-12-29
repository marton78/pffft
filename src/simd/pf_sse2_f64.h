// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for double with SSE2: four lanes in two registers of 128 bits.

`pf_ops.h` describes the functions and members of the struct. The comments here say only what is
special about SSE2.
*/

#ifndef PF_SSE2_F64_H
#define PF_SSE2_F64_H

#include "../pffft_config.h"
#include "pf_may_alias.h"
#include "pf_ops_settings.h"

#if defined(__SSE2__)
#  include <emmintrin.h>
namespace {
/// The operations for four doubles in two registers.
struct Sse2F64x4
{
  static constexpr int lanes = 4;

  using Scalar = double;

  /// The lanes 0 and 1 are in `lo`, the lanes 2 and 3 in `hi`.
  struct PF_MAY_ALIAS Vec
  {
    __m128d lo, hi;
  };
  using Reg = Vec;

  /// A vector and its lanes.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  // more than the instructions of SSE2 need: pf_avx_f64.h says why
  static constexpr int buffer_align = 32;
  static constexpr int stack_align  = alignof(Vec);

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  // The functions for arithmetic take vectors by value. With references, and loads of single
  // halves, some loops that Clang makes for the real radices 3 and 5 are longer.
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
  static ALWAYS_INLINE(void) prefetch(const void* p) { _mm_prefetch(static_cast<const char*>(p), _MM_HINT_T0); }

  // All shuffles are _mm_shuffle_pd. _mm_unpacklo_pd and _mm_unpackhi_pd do the same, but with them
  // GCC copies more registers, and the loops of split_top<4, 1> are longer.
  //
  // interleave2() and uninterleave2() take references. So they can load the lower halves of both
  // inputs before the upper halves.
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
}  // namespace
#  define PF_OPS Sse2F64x4
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_NO_MADD

#  define SIMD_SZ 4

#  define VARCH "SSE2"

#endif
#endif
