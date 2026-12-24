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
/* Two alignments matter here:
   - The interface asks for buffers aligned to 32 bytes, with every x86 backend
     for double (pffft_double.h). aligned() checks this, and so do the
     assertions of a debug build.
   - The type Vec tells the compiler which addresses the instructions must take.
     The vectors of the SSE2 backend are aligned to 16 bytes, so a release build
     with that backend also runs on buffers aligned to 16 bytes, such as those of
     glibc's malloc.
   A build that dispatches at run time must not fault on such a buffer when it
   chooses AVX instead of SSE2. PFFFT_AVX_DOUBLE_UNALIGNED, which its variants
   above the baseline define, aligns Vec to 16 bytes instead of 32. GCC, Clang and
   clang-cl then load and store with vmovupd, which takes any address and is as
   fast as vmovapd on aligned data. With 32 bytes they emit vmovapd, which faults
   on a buffer aligned to 16 bytes. */
namespace {
struct AvxF64x4
{
  static constexpr int  lanes          = 4;
  static constexpr bool requires_align = true;

  using Scalar = double;
#if defined(PFFFT_AVX_DOUBLE_UNALIGNED) && (defined(__GNUC__) || defined(__clang__))
  using Vec __attribute__((aligned(16))) = __m256d;
  static constexpr int stack_align       = 64; /* the type aligns an array less than its registers */
#else
  using Vec                        = __m256d;
  static constexpr int stack_align = alignof(Vec);
#endif
  using Reg = Vec;
  /* with PFFFT_AVX_DOUBLE_UNALIGNED: clang-cl lays records out as Microsoft's
     ABI does, where the union would keep the 32 bytes of __m256d whatever Vec
     says; packed and aligned to 16 it has 16 in both layouts */
#if defined(PFFFT_AVX_DOUBLE_UNALIGNED) && (defined(__GNUC__) || defined(__clang__))
  union __attribute__((packed, aligned(16))) PF_MAY_ALIAS Union
#else
  union PF_MAY_ALIAS Union
#endif
  {
    Vec    v;
    Scalar f[lanes];
  };

  static ALWAYS_INLINE(Vec) zero() { return _mm256_setzero_pd(); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm256_set1_pd(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm256_add_pd(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm256_sub_pd(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm256_mul_pd(a, b); }
#ifdef PFFFT_X86_HAVE_FMA /* pf_fma_x86.h */
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm256_fmadd_pd(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm256_fnmadd_pd(a, b, c); }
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
#  ifndef PFFFT_X86_HAVE_FMA
#    define PF_OPS_ARITHMETIC PF_ARITHMETIC_NO_MADD
#  endif

/* 4 doubles by simd vector */
#  define SIMD_SZ 4

#  define VARCH "AVX"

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

