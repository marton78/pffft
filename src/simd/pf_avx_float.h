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

#ifndef PF_AVX_FLT_H
#define PF_AVX_FLT_H

/*
  Single precision with eight lanes (AVX2 and FMA, x86-64): the struct
  PF_OPS_EIGHT, next to the four-lane struct of pf_sse1_float.h (PF_OPS).
  pffft runs the complex transforms up to eight_lanes_max_complex bytes
  (pffft_tuning_t) with it. PFFFT_DISABLE_WIDE leaves it out, with the
  other 256-bit kernels of float. 32-bit x86, with 8 vector registers,
  does not get it.
*/
#include "pf_fma_x86.h"
#if !defined(PFFFT_SIMD_DISABLE) && !defined(PFFFT_DISABLE_WIDE) && defined(PFFFT_X86_HAVE_FMA) && \
    defined(__AVX2__) && !defined(_M_ARM64EC) && (defined(__x86_64__) || defined(_M_X64))
#include <immintrin.h>
/* the vectors aligned to 16 bytes, as the four-lane struct's: the transforms
   take float buffers aligned to 16 bytes. GCC, Clang and clang-cl then load
   and store them with vmovups, which costs nothing on aligned data; with
   32, they would emit vmovaps, which faults there. (pf_avx_double.h does
   the same.) */
namespace {
struct AvxF32x8
{
  static constexpr int  lanes          = 8;
  static constexpr bool requires_align = true;

  using Scalar = float;
#  if defined(__GNUC__) || defined(__clang__)
  using Vec __attribute__((aligned(16))) = __m256;
#  else
  using Vec = __m256;
#  endif
  using Reg = Vec;
#  if defined(__GNUC__) || defined(__clang__)
  union __attribute__((packed, aligned(16))) PF_MAY_ALIAS Union
#  else
  union PF_MAY_ALIAS Union
#  endif
  {
    Vec    v;
    Scalar f[lanes];
  };
  static constexpr int stack_align = 64; /* the type aligns an array less than its registers */
  static constexpr int arithmetic  = PF_ARITHMETIC_CALLS;
  static constexpr int shuffles    = PF_SHUFFLES_IN_ORDER;

  static ALWAYS_INLINE(Vec) zero() { return _mm256_setzero_ps(); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm256_set1_ps(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm256_add_ps(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm256_sub_ps(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm256_mul_ps(a, b); }
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm256_fmadd_ps(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm256_fnmadd_ps(a, b, c); }
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return _mm256_loadu_ps(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return _mm256_loadu_ps(p); }
  static ALWAYS_INLINE(bool) aligned(const void* p) { return ((uintptr_t) p & 0xF) == 0; }
  static ALWAYS_INLINE(void) prefetch(const void* p) { _mm_prefetch((const char*) p, _MM_HINT_T0); }

  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const Vec t0 = _mm256_unpacklo_ps(a, b); /* a0 b0 a1 b1 | a4 b4 a5 b5 */
    const Vec t1 = _mm256_unpackhi_ps(a, b); /* a2 b2 a3 b3 | a6 b6 a7 b7 */
    lo           = _mm256_permute2f128_ps(t0, t1, 0x20);
    hi           = _mm256_permute2f128_ps(t0, t1, 0x31);
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    const Vec lo = _mm256_permute2f128_ps(a, b, 0x20);
    const Vec hi = _mm256_permute2f128_ps(a, b, 0x31);
    even         = _mm256_shuffle_ps(lo, hi, _MM_SHUFFLE(2, 0, 2, 0));
    odd          = _mm256_shuffle_ps(lo, hi, _MM_SHUFFLE(3, 1, 3, 1));
  }

  /* The halves of rows l and l + 4 meet in the load (vinsertf128 from
     memory, which takes no shuffle port), then 4x4 transposes within the
     128-bit lanes: 16 shuffles where a transpose of the loaded rows takes
     24, all on the one shuffle port of Intel's cores. */
  static ALWAYS_INLINE(void) load_transpose8(const Vec* v, int st, Vec& r0, Vec& r1, Vec& r2,
                                             Vec& r3, Vec& r4, Vec& r5, Vec& r6, Vec& r7)
  {
    const Scalar* p = (const Scalar*) v;
    const int     s = 8 * st;
    r0              = load_halves(p, p + 4 * s);
    r1              = load_halves(p + s, p + 5 * s);
    r2              = load_halves(p + 2 * s, p + 6 * s);
    r3              = load_halves(p + 3 * s, p + 7 * s);
    r4              = load_halves(p + 4, p + 4 * s + 4);
    r5              = load_halves(p + s + 4, p + 5 * s + 4);
    r6              = load_halves(p + 2 * s + 4, p + 6 * s + 4);
    r7              = load_halves(p + 3 * s + 4, p + 7 * s + 4);
    transpose4_in_lanes(r0, r1, r2, r3, r4, r5, r6, r7);
  }
  /* the inverse: the transposes within the lanes, then each half stored where
     it belongs, with no shuffle across the lanes */
  static ALWAYS_INLINE(void) store_transpose8(Vec* v, int st, Vec r0, Vec r1, Vec r2, Vec r3,
                                              Vec r4, Vec r5, Vec r6, Vec r7)
  {
    Scalar*   p = (Scalar*) v;
    const int s = 8 * st;
    transpose4_in_lanes(r0, r1, r2, r3, r4, r5, r6, r7);
    store_halves(p, p + 4 * s, r0);
    store_halves(p + s, p + 5 * s, r1);
    store_halves(p + 2 * s, p + 6 * s, r2);
    store_halves(p + 3 * s, p + 7 * s, r3);
    store_halves(p + 4, p + 4 * s + 4, r4);
    store_halves(p + s + 4, p + 5 * s + 4, r5);
    store_halves(p + 2 * s + 4, p + 6 * s + 4, r6);
    store_halves(p + 3 * s + 4, p + 7 * s + 4, r7);
  }

  /* a blend, which runs on more ports than a shuffle */
  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return _mm256_blend_ps(a, b, 0x0F); }

private:
  /* the 4 floats at lo and the 4 at hi */
  static ALWAYS_INLINE(Vec) load_halves(const Scalar* lo, const Scalar* hi)
  {
    return _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(lo)), _mm_loadu_ps(hi), 1);
  }
  static ALWAYS_INLINE(void) store_halves(Scalar* lo, Scalar* hi, Vec v)
  {
    _mm_storeu_ps(lo, _mm256_castps256_ps128(v));
    _mm_storeu_ps(hi, _mm256_extractf128_ps(v, 1));
  }
  /* 4x4 transposes in place, of r0..r3 and of r4..r7: each group has one matrix
     in its lower and one in its upper 128-bit lanes. Both groups are in one
     function: a call per group makes GCC's loop of cplx_finalize_reorder
     longer. */
  static ALWAYS_INLINE(void) transpose4_in_lanes(Vec& r0, Vec& r1, Vec& r2, Vec& r3, Vec& r4,
                                                 Vec& r5, Vec& r6, Vec& r7)
  {
    const Vec t0 = _mm256_unpacklo_ps(r0, r1), t1 = _mm256_unpackhi_ps(r0, r1);
    const Vec t2 = _mm256_unpacklo_ps(r2, r3), t3 = _mm256_unpackhi_ps(r2, r3);
    const Vec t4 = _mm256_unpacklo_ps(r4, r5), t5 = _mm256_unpackhi_ps(r4, r5);
    const Vec t6 = _mm256_unpacklo_ps(r6, r7), t7 = _mm256_unpackhi_ps(r6, r7);
    r0           = _mm256_shuffle_ps(t0, t2, _MM_SHUFFLE(1, 0, 1, 0));
    r1           = _mm256_shuffle_ps(t0, t2, _MM_SHUFFLE(3, 2, 3, 2));
    r2           = _mm256_shuffle_ps(t1, t3, _MM_SHUFFLE(1, 0, 1, 0));
    r3           = _mm256_shuffle_ps(t1, t3, _MM_SHUFFLE(3, 2, 3, 2));
    r4           = _mm256_shuffle_ps(t4, t6, _MM_SHUFFLE(1, 0, 1, 0));
    r5           = _mm256_shuffle_ps(t4, t6, _MM_SHUFFLE(3, 2, 3, 2));
    r6           = _mm256_shuffle_ps(t5, t7, _MM_SHUFFLE(1, 0, 1, 0));
    r7           = _mm256_shuffle_ps(t5, t7, _MM_SHUFFLE(3, 2, 3, 2));
  }
};
} /* namespace */
#  define PF_OPS_EIGHT AvxF32x8
#endif

#endif /* PF_AVX_FLT_H */
