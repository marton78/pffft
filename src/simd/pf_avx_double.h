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

#ifndef PF_AVX_DBL_H
#define PF_AVX_DBL_H

/* AVX, double, 4 lanes: the operations as pf_ops.h describes them */
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(__AVX__)
#include <immintrin.h>
#include "pf_fma_x86.h"
/* PFFFT_AVX_DOUBLE_UNALIGNED, set by the variants above the baseline of a build that
   dispatches at run time: vectors aligned to 16 bytes, not 32. GCC, Clang and
   clang-cl then load and store the vectors with vmovupd, which takes the
   buffers aligned to 16 bytes that the SSE2 baseline takes (glibc's malloc
   gives them), at the speed of aligned ones; with 32 they emit vmovapd,
   which faults there. */
namespace {
struct AvxF64x4
{
  using Scalar = double;
#if defined(PFFFT_AVX_DOUBLE_UNALIGNED) && (defined(__GNUC__) || defined(__clang__))
  using Vec __attribute__((aligned(16))) = __m256d;
#  define PF_STACK_ARRAY_ALIGN __attribute__((aligned(64))) /* the type no longer aligns them */
#else
  using Vec = __m256d;
#endif

  static ALWAYS_INLINE(Vec) zero() { return _mm256_setzero_pd(); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm256_set1_pd(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm256_add_pd(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm256_sub_pd(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm256_mul_pd(a, b); }
/* see pf_fma_x86.h for why this is not just defined(__FMA__) */
#ifdef PFFFT_X86_HAVE_FMA
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm256_fmadd_pd(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm256_fnmadd_pd(a, b, c); }
#else
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return add(mul(a, b), c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return sub(c, mul(a, b)); }
#endif
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return _mm256_load_pd(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return _mm256_loadu_pd(p); }
  static ALWAYS_INLINE(bool) aligned(const void* p) { return ((uintptr_t) p & 0x1F) == 0; }

  /* Two shuffles within the 128-bit lanes and two across them. Spelled with
     extracts and inserts of the 128-bit halves it took eight, which GCC and
     MSVC emit as written (Clang merges some of them). */
  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const Vec even = _mm256_unpacklo_pd(a, b); /* a0 b0 a2 b2 */
    const Vec odd  = _mm256_unpackhi_pd(a, b); /* a1 b1 a3 b3 */
    lo             = _mm256_permute2f128_pd(even, odd, 0x20);
    hi             = _mm256_permute2f128_pd(even, odd, 0x31);
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    const Vec lo = _mm256_permute2f128_pd(a, b, 0x20); /* a0 a1 b0 b1 */
    const Vec hi = _mm256_permute2f128_pd(a, b, 0x31); /* a2 a3 b2 b3 */
    even         = _mm256_unpacklo_pd(lo, hi);
    odd          = _mm256_unpackhi_pd(lo, hi);
  }
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    const Vec t0 = _mm256_shuffle_pd(r0, r1, 0x0);
    const Vec t2 = _mm256_shuffle_pd(r0, r1, 0xF);
    const Vec t1 = _mm256_shuffle_pd(r2, r3, 0x0);
    const Vec t3 = _mm256_shuffle_pd(r2, r3, 0xF);
    r0           = _mm256_permute2f128_pd(t0, t1, 0x20);
    r1           = _mm256_permute2f128_pd(t2, t3, 0x20);
    r2           = _mm256_permute2f128_pd(t0, t1, 0x31);
    r3           = _mm256_permute2f128_pd(t2, t3, 0x31);
  }

  /* a blend, which is not a shuffle: on Intel it runs on more ports than port 5 */
  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return _mm256_blend_pd(a, b, 0x3); }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s)
  {
    return _mm256_blend_pd(a, _mm256_castpd128_pd256(_mm_set_sd(s)), 0x1);
  }
  static ALWAYS_INLINE(Vec) reverse(Vec a)
  {
    const __m128d lo = _mm_permute_pd(_mm256_extractf128_pd(a, 1), 1);
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(lo), _mm_permute_pd(_mm256_castpd256_pd128(a), 1), 1);
  }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a)
  {
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm256_extractf128_pd(a, 1)), _mm256_castpd256_pd128(a), 1);
  }

  /* The 128-bit halves of a vector as pairs of doubles, for the reorder
     kernels (pffft_priv_impl.h): with them interleave2 into memory and
     uninterleave2 from memory need no shuffle across the halves, the work of
     port 5 on Intel. */
  /* lo = [a0 b0 a2 b2], hi = [a1 b1 a3 b3] */
  static ALWAYS_INLINE(void) pairs(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    lo = _mm256_unpacklo_pd(a, b);
    hi = _mm256_unpackhi_pd(a, b);
  }
  /* [v0 v1], [v2 v3] to p, aligned to 16 bytes */
  static ALWAYS_INLINE(void) store_pair_lo(Scalar* p, Vec v) { _mm_store_pd(p, _mm256_castpd256_pd128(v)); }
  static ALWAYS_INLINE(void) store_pair_hi(Scalar* p, Vec v) { _mm_store_pd(p, _mm256_extractf128_pd(v, 1)); }
  /* [p[0] p[1] q[0] q[1]] */
  static ALWAYS_INLINE(Vec) load_pairs(const Scalar* p, const Scalar* q)
  {
#ifdef PFFFT_AVX_DOUBLE_UNALIGNED
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(p)), _mm_loadu_pd(q), 1);
#else
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_load_pd(p)), _mm_load_pd(q), 1);
#endif
  }
};
} /* namespace */
#  define PF_OPS AvxF64x4

/* 4 doubles by simd vector */
#  define SIMD_SZ 4

PF_LOCAL_TYPES_BEGIN
using v4sf = AvxF64x4::Vec;
/* with PFFFT_AVX_DOUBLE_UNALIGNED: clang-cl lays records out as Microsoft's ABI does,
   where the union would keep the 32 bytes of __m256d whatever v4sf says;
   packed and aligned to 16 it has 16 in both layouts */
#if defined(PFFFT_AVX_DOUBLE_UNALIGNED) && (defined(__GNUC__) || defined(__clang__))
typedef union __attribute__((packed, aligned(16))) PF_MAY_ALIAS v4sf_union {
#else
typedef union PF_MAY_ALIAS v4sf_union {
#endif
  v4sf  v;
  double f[SIMD_SZ];
} v4sf_union;
PF_LOCAL_TYPES_END

#  define VARCH "AVX"
#  define VREQUIRES_ALIGN 1

/* the pairs, which only this backend has. VPAIRS_LOADS_ONLY: the stores take
   whole vectors, the loads pairs. clang with AVX-512 keeps the pairs of the
   stores apart (two 128-bit stores, the upper half extracted by a shuffle)
   where with AVX2 it joins them into whole vectors again, and its two-source
   permutes (vpermt2pd) make whole vectors with fewer shuffles than the pairs
   take. */
#  if defined(__clang__) && defined(__AVX512F__)
#    define VPAIRS_LOADS_ONLY 1
#  endif
#  define VPAIRS(a, b, lo, hi) Ops::pairs(a, b, lo, hi)
#  define VSTORE_PAIR_LO(p, v) Ops::store_pair_lo(p, v)
#  define VSTORE_PAIR_HI(p, v) Ops::store_pair_hi(p, v)
#  define VLOAD_PAIRS(p, q)    Ops::load_pairs(p, q)

#endif

#endif /* PF_AVX_DBL_H */

