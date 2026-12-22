/* Copyright (c) 2026  Marton Danoczy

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


#ifndef PF_AVX512_DBL_H
#define PF_AVX512_DBL_H

/*
  Double precision with eight lanes (AVX-512F, x86-64): the backend of the
  eight-lane copy of pffft (PFFFT_EIGHT_LANES, see pffft_double_eight.cpp),
  which runs the complex transforms that its four-lane copy (AVX) hands it
  (eight_lanes_max_complex of pffft_tuning_t). PF_EIGHT_LANES_F64 tells both
  copies that the compiler targets it; PFFFT_DISABLE_WIDE leaves it out, as
  it does the wider kernels of float. It needs AVX-512F only.
*/
#include "pf_fma_x86.h"
#if !defined(PFFFT_SIMD_DISABLE) && !defined(PFFFT_DISABLE_WIDE) && defined(PFFFT_X86_HAVE_FMA) && \
    defined(__AVX512F__) && !defined(_M_ARM64EC) && (defined(__x86_64__) || defined(_M_X64))
#  define PF_EIGHT_LANES_F64 1
#endif

#if !defined(SIMD_SZ) && defined(PFFFT_EIGHT_LANES) && defined(PF_EIGHT_LANES_F64)
#include <immintrin.h>
/* the vectors aligned to 16 bytes, so that the transforms take the buffers
   that the four-lane copies take (see pf_avx_double.h): GCC, Clang and
   clang-cl then load and store them with vmovupd, which costs nothing on
   aligned data. */
namespace {
struct Avx512F64x8
{
  using Scalar = double;
#  if defined(__GNUC__) || defined(__clang__)
  using Vec __attribute__((aligned(16))) = __m512d;
#    define PF_STACK_ARRAY_ALIGN __attribute__((aligned(64))) /* the type no longer aligns them */
#  else
  using Vec = __m512d;
#  endif

  static ALWAYS_INLINE(Vec) zero() { return _mm512_setzero_pd(); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm512_set1_pd(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm512_add_pd(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm512_sub_pd(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm512_mul_pd(a, b); }
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm512_fmadd_pd(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm512_fnmadd_pd(a, b, c); }
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return _mm512_loadu_pd(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return _mm512_loadu_pd(p); }
  static ALWAYS_INLINE(bool) aligned(const void* p) { return ((uintptr_t) p & 0x1F) == 0; }

  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    lo = _mm512_permutex2var_pd(a, idx(0, 8, 1, 9, 2, 10, 3, 11), b);
    hi = _mm512_permutex2var_pd(a, idx(4, 12, 5, 13, 6, 14, 7, 15), b);
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    even = _mm512_permutex2var_pd(a, idx(0, 2, 4, 6, 8, 10, 12, 14), b);
    odd  = _mm512_permutex2var_pd(a, idx(1, 3, 5, 7, 9, 11, 13, 15), b);
  }

  static ALWAYS_INLINE(void) load_transpose8(const Vec* p, int st, Vec& r0, Vec& r1, Vec& r2,
                                             Vec& r3, Vec& r4, Vec& r5, Vec& r6, Vec& r7)
  {
    r0 = p[0];
    r1 = p[st];
    r2 = p[2 * st];
    r3 = p[3 * st];
    r4 = p[4 * st];
    r5 = p[5 * st];
    r6 = p[6 * st];
    r7 = p[7 * st];
    transpose8(r0, r1, r2, r3, r4, r5, r6, r7);
  }
  static ALWAYS_INLINE(void) store_transpose8(Vec* p, int st, Vec r0, Vec r1, Vec r2, Vec r3,
                                              Vec r4, Vec r5, Vec r6, Vec r7)
  {
    transpose8(r0, r1, r2, r3, r4, r5, r6, r7);
    p[0]      = r0;
    p[st]     = r1;
    p[2 * st] = r2;
    p[3 * st] = r3;
    p[4 * st] = r4;
    p[5 * st] = r5;
    p[6 * st] = r6;
    p[7 * st] = r7;
  }

  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return _mm512_mask_blend_pd(0x0F, a, b); }

private:
  /* lane indices of _mm512_permutex2var_pd(a, idx, b): 0-7 from a, 8-15 from b */
  static ALWAYS_INLINE(__m512i) idx(int i0, int i1, int i2, int i3, int i4, int i5, int i6, int i7)
  {
    return _mm512_set_epi64(i7, i6, i5, i4, i3, i2, i1, i0);
  }

  /* pairs of rows (unpack), then pairs of pairs of 128-bit lanes
     (permutex2var), then the two 256-bit halves (shuffle_f64x2) */
  static ALWAYS_INLINE(void) transpose8(Vec& r0, Vec& r1, Vec& r2, Vec& r3, Vec& r4, Vec& r5,
                                        Vec& r6, Vec& r7)
  {
    const Vec     t0 = _mm512_unpacklo_pd(r0, r1), t1 = _mm512_unpackhi_pd(r0, r1);
    const Vec     t2 = _mm512_unpacklo_pd(r2, r3), t3 = _mm512_unpackhi_pd(r2, r3);
    const Vec     t4 = _mm512_unpacklo_pd(r4, r5), t5 = _mm512_unpackhi_pd(r4, r5);
    const Vec     t6 = _mm512_unpacklo_pd(r6, r7), t7 = _mm512_unpackhi_pd(r6, r7);
    const __m512i lo = idx(0, 1, 8, 9, 4, 5, 12, 13);
    const __m512i hi = idx(2, 3, 10, 11, 6, 7, 14, 15);
    const Vec     u0 = _mm512_permutex2var_pd(t0, lo, t2); /* columns 0, 4 of rows 0-3 */
    const Vec     u1 = _mm512_permutex2var_pd(t1, lo, t3); /* 1, 5 */
    const Vec     u2 = _mm512_permutex2var_pd(t0, hi, t2); /* 2, 6 */
    const Vec     u3 = _mm512_permutex2var_pd(t1, hi, t3); /* 3, 7 */
    const Vec     v0 = _mm512_permutex2var_pd(t4, lo, t6); /* the same of rows 4-7 */
    const Vec     v1 = _mm512_permutex2var_pd(t5, lo, t7);
    const Vec     v2 = _mm512_permutex2var_pd(t4, hi, t6);
    const Vec     v3 = _mm512_permutex2var_pd(t5, hi, t7);
    r0               = _mm512_shuffle_f64x2(u0, v0, 0x44);
    r1               = _mm512_shuffle_f64x2(u1, v1, 0x44);
    r2               = _mm512_shuffle_f64x2(u2, v2, 0x44);
    r3               = _mm512_shuffle_f64x2(u3, v3, 0x44);
    r4               = _mm512_shuffle_f64x2(u0, v0, 0xEE);
    r5               = _mm512_shuffle_f64x2(u1, v1, 0xEE);
    r6               = _mm512_shuffle_f64x2(u2, v2, 0xEE);
    r7               = _mm512_shuffle_f64x2(u3, v3, 0xEE);
  }
};
} /* namespace */
#  define PF_OPS Avx512F64x8

/* 8 doubles by simd vector */
#  define SIMD_SZ 8
/* a vector per cache line: the passes are slower with prefetches than
   without (PF_PREFETCH in pffft_priv_impl.h) */
#  define PF_NO_PREFETCH

PF_LOCAL_TYPES_BEGIN
using v4sf = Avx512F64x8::Vec;
#if defined(__GNUC__) || defined(__clang__)
typedef union __attribute__((packed, aligned(16))) PF_MAY_ALIAS v4sf_union {
#else
typedef union PF_MAY_ALIAS v4sf_union {
#endif
  v4sf  v;
  double f[8];
} v4sf_union;
PF_LOCAL_TYPES_END

#  define VARCH "AVX512"
#  define VREQUIRES_ALIGN 1

#endif

#endif /* PF_AVX512_DBL_H */
