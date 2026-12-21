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
  Single precision with eight lanes (AVX2 and FMA, x86-64): the backend of
  the eight-lane copy of pffft (PFFFT_EIGHT_LANES, see pffft_eight.cpp),
  which runs the complex transforms that its four-lane copy hands it
  (eight_lanes_max_complex of pffft_tuning_t). PF_EIGHT_LANES_F32 tells
  both copies that the compiler targets it; PFFFT_DISABLE_WIDE leaves it
  out, with the other 256-bit kernels of float. 32-bit x86, with 8 vector
  registers, does not get it.
*/
#include "pf_fma_x86.h"
#if !defined(PFFFT_SIMD_DISABLE) && !defined(PFFFT_DISABLE_WIDE) && defined(PFFFT_X86_HAVE_FMA) && \
    defined(__AVX2__) && !defined(_M_ARM64EC) && (defined(__x86_64__) || defined(_M_X64))
#  define PF_EIGHT_LANES_F32 1
#endif

#if !defined(SIMD_SZ) && defined(PFFFT_EIGHT_LANES) && defined(PF_EIGHT_LANES_F32)
#include <immintrin.h>
/* the vectors aligned to 16 bytes, as the four-lane copy's: the transforms
   take float buffers aligned to 16 bytes. GCC, Clang and clang-cl then load
   and store them with vmovups, which costs nothing on aligned data; with
   32, they would emit vmovaps, which faults there. (pf_avx_double.h does
   the same.) */
PF_LOCAL_TYPES_BEGIN
#if defined(__GNUC__) || defined(__clang__)
typedef __m256 v4sf __attribute__((aligned(16)));
#  define PF_STACK_ARRAY_ALIGN __attribute__((aligned(64))) /* the type no longer aligns them */
typedef union __attribute__((packed, aligned(16))) PF_MAY_ALIAS v4sf_union {
#else
typedef __m256 v4sf;
typedef union PF_MAY_ALIAS v4sf_union {
#endif
  v4sf  v;
  float f[8];
} v4sf_union;
PF_LOCAL_TYPES_END

/* 8 floats by simd vector */
#  define SIMD_SZ 8

#  define VARCH "AVX2"
#  define VREQUIRES_ALIGN 1
#  define VZERO() _mm256_setzero_ps()
#  define VMUL(a,b) _mm256_mul_ps(a,b)
#  define VADD(a,b) _mm256_add_ps(a,b)
#  define VMADD(a,b,c) _mm256_fmadd_ps(a,b,c)
#  define VMSUB(a,b,c) _mm256_fnmadd_ps(a,b,c)
#  define VSUB(a,b) _mm256_sub_ps(a,b)
#  define LD_PS1(p) _mm256_set1_ps(p)
#  define VLOAD_UNALIGNED(ptr)  _mm256_loadu_ps(ptr)
#  define VLOAD_ALIGNED(ptr)    _mm256_loadu_ps(ptr)

/* out1 = [in1[0] in2[0] in1[1] in2[1] in1[2] in2[2] in1[3] in2[3]], out2 the
   same of lanes 4 to 7 */
#  define INTERLEAVE2(in1, in2, out1, out2) {                                  \
    __m256 lo__ = _mm256_unpacklo_ps(in1, in2); /* a0 b0 a1 b1 | a4 b4 a5 b5 */ \
    __m256 hi__ = _mm256_unpackhi_ps(in1, in2); /* a2 b2 a3 b3 | a6 b6 a7 b7 */ \
    out1 = _mm256_permute2f128_ps(lo__, hi__, 0x20);                           \
    out2 = _mm256_permute2f128_ps(lo__, hi__, 0x31);                           \
  }
/* out1 = [in1[0] in1[2] in1[4] in1[6] in2[0] in2[2] in2[4] in2[6]], out2 the
   odd lanes */
#  define UNINTERLEAVE2(in1, in2, out1, out2) {                                \
    __m256 lo__ = _mm256_permute2f128_ps(in1, in2, 0x20);                      \
    __m256 hi__ = _mm256_permute2f128_ps(in1, in2, 0x31);                      \
    out1 = _mm256_shuffle_ps(lo__, hi__, _MM_SHUFFLE(2,0,2,0));                \
    out2 = _mm256_shuffle_ps(lo__, hi__, _MM_SHUFFLE(3,1,3,1));                \
  }

/* transposes the 8x8 matrix whose rows are r0..r7, in place */
#  define VTRANSPOSE8(r0, r1, r2, r3, r4, r5, r6, r7) {                        \
    __m256 t0__ = _mm256_unpacklo_ps(r0, r1), t1__ = _mm256_unpackhi_ps(r0, r1); \
    __m256 t2__ = _mm256_unpacklo_ps(r2, r3), t3__ = _mm256_unpackhi_ps(r2, r3); \
    __m256 t4__ = _mm256_unpacklo_ps(r4, r5), t5__ = _mm256_unpackhi_ps(r4, r5); \
    __m256 t6__ = _mm256_unpacklo_ps(r6, r7), t7__ = _mm256_unpackhi_ps(r6, r7); \
    __m256 s0__ = _mm256_shuffle_ps(t0__, t2__, _MM_SHUFFLE(1,0,1,0));         \
    __m256 s1__ = _mm256_shuffle_ps(t0__, t2__, _MM_SHUFFLE(3,2,3,2));         \
    __m256 s2__ = _mm256_shuffle_ps(t1__, t3__, _MM_SHUFFLE(1,0,1,0));         \
    __m256 s3__ = _mm256_shuffle_ps(t1__, t3__, _MM_SHUFFLE(3,2,3,2));         \
    __m256 s4__ = _mm256_shuffle_ps(t4__, t6__, _MM_SHUFFLE(1,0,1,0));         \
    __m256 s5__ = _mm256_shuffle_ps(t4__, t6__, _MM_SHUFFLE(3,2,3,2));         \
    __m256 s6__ = _mm256_shuffle_ps(t5__, t7__, _MM_SHUFFLE(1,0,1,0));         \
    __m256 s7__ = _mm256_shuffle_ps(t5__, t7__, _MM_SHUFFLE(3,2,3,2));         \
    r0 = _mm256_permute2f128_ps(s0__, s4__, 0x20);                             \
    r1 = _mm256_permute2f128_ps(s1__, s5__, 0x20);                             \
    r2 = _mm256_permute2f128_ps(s2__, s6__, 0x20);                             \
    r3 = _mm256_permute2f128_ps(s3__, s7__, 0x20);                             \
    r4 = _mm256_permute2f128_ps(s0__, s4__, 0x31);                             \
    r5 = _mm256_permute2f128_ps(s1__, s5__, 0x31);                             \
    r6 = _mm256_permute2f128_ps(s2__, s6__, 0x31);                             \
    r7 = _mm256_permute2f128_ps(s3__, s7__, 0x31);                             \
  }

/* VTRANSPOSE8 of the 8 vectors at p, p + st, ..., p + 7*st (st in vectors),
   loaded into r0..r7: the halves of rows l and l+4 meet in the load
   (vinsertf128 from memory, which takes no shuffle port), then 4x4
   transposes within the 128-bit lanes. 16 shuffles where VTRANSPOSE8 takes
   24, all on the one shuffle port of Intel's cores. */
#  define VLOAD_TRANSPOSE8(p, st, r0, r1, r2, r3, r4, r5, r6, r7) {             \
    const float *q__ = (const float *)(p);                                     \
    const int s__ = 8*(st);                                                    \
    __m256 u0__ = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(q__)), _mm_loadu_ps(q__ + 4*s__), 1); \
    __m256 u1__ = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(q__ + s__)), _mm_loadu_ps(q__ + 5*s__), 1); \
    __m256 u2__ = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(q__ + 2*s__)), _mm_loadu_ps(q__ + 6*s__), 1); \
    __m256 u3__ = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(q__ + 3*s__)), _mm_loadu_ps(q__ + 7*s__), 1); \
    __m256 u4__ = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(q__ + 4)), _mm_loadu_ps(q__ + 4*s__ + 4), 1); \
    __m256 u5__ = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(q__ + s__ + 4)), _mm_loadu_ps(q__ + 5*s__ + 4), 1); \
    __m256 u6__ = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(q__ + 2*s__ + 4)), _mm_loadu_ps(q__ + 6*s__ + 4), 1); \
    __m256 u7__ = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(q__ + 3*s__ + 4)), _mm_loadu_ps(q__ + 7*s__ + 4), 1); \
    __m256 t0__ = _mm256_unpacklo_ps(u0__, u1__), t1__ = _mm256_unpackhi_ps(u0__, u1__); \
    __m256 t2__ = _mm256_unpacklo_ps(u2__, u3__), t3__ = _mm256_unpackhi_ps(u2__, u3__); \
    __m256 t4__ = _mm256_unpacklo_ps(u4__, u5__), t5__ = _mm256_unpackhi_ps(u4__, u5__); \
    __m256 t6__ = _mm256_unpacklo_ps(u6__, u7__), t7__ = _mm256_unpackhi_ps(u6__, u7__); \
    r0 = _mm256_shuffle_ps(t0__, t2__, _MM_SHUFFLE(1,0,1,0));                  \
    r1 = _mm256_shuffle_ps(t0__, t2__, _MM_SHUFFLE(3,2,3,2));                  \
    r2 = _mm256_shuffle_ps(t1__, t3__, _MM_SHUFFLE(1,0,1,0));                  \
    r3 = _mm256_shuffle_ps(t1__, t3__, _MM_SHUFFLE(3,2,3,2));                  \
    r4 = _mm256_shuffle_ps(t4__, t6__, _MM_SHUFFLE(1,0,1,0));                  \
    r5 = _mm256_shuffle_ps(t4__, t6__, _MM_SHUFFLE(3,2,3,2));                  \
    r6 = _mm256_shuffle_ps(t5__, t7__, _MM_SHUFFLE(1,0,1,0));                  \
    r7 = _mm256_shuffle_ps(t5__, t7__, _MM_SHUFFLE(3,2,3,2));                  \
  }

/* VTRANSPOSE8 of r0..r7, stored to p, p + st, ..., p + 7*st (st in vectors):
   4x4 transposes within the 128-bit lanes, then each half stored where it
   belongs (no cross-lane shuffle) */
#  define VSTORE_TRANSPOSE8(p, st, r0, r1, r2, r3, r4, r5, r6, r7) {            \
    float *q__ = (float *)(p);                                                 \
    const int s__ = 8*(st);                                                    \
    __m256 t0__ = _mm256_unpacklo_ps(r0, r1), t1__ = _mm256_unpackhi_ps(r0, r1); \
    __m256 t2__ = _mm256_unpacklo_ps(r2, r3), t3__ = _mm256_unpackhi_ps(r2, r3); \
    __m256 t4__ = _mm256_unpacklo_ps(r4, r5), t5__ = _mm256_unpackhi_ps(r4, r5); \
    __m256 t6__ = _mm256_unpacklo_ps(r6, r7), t7__ = _mm256_unpackhi_ps(r6, r7); \
    __m256 u0__ = _mm256_shuffle_ps(t0__, t2__, _MM_SHUFFLE(1,0,1,0));         \
    __m256 u1__ = _mm256_shuffle_ps(t0__, t2__, _MM_SHUFFLE(3,2,3,2));         \
    __m256 u2__ = _mm256_shuffle_ps(t1__, t3__, _MM_SHUFFLE(1,0,1,0));         \
    __m256 u3__ = _mm256_shuffle_ps(t1__, t3__, _MM_SHUFFLE(3,2,3,2));         \
    __m256 u4__ = _mm256_shuffle_ps(t4__, t6__, _MM_SHUFFLE(1,0,1,0));         \
    __m256 u5__ = _mm256_shuffle_ps(t4__, t6__, _MM_SHUFFLE(3,2,3,2));         \
    __m256 u6__ = _mm256_shuffle_ps(t5__, t7__, _MM_SHUFFLE(1,0,1,0));         \
    __m256 u7__ = _mm256_shuffle_ps(t5__, t7__, _MM_SHUFFLE(3,2,3,2));         \
    _mm_storeu_ps(q__, _mm256_castps256_ps128(u0__));                          \
    _mm_storeu_ps(q__ + 4, _mm256_castps256_ps128(u4__));                      \
    _mm_storeu_ps(q__ + s__, _mm256_castps256_ps128(u1__));                    \
    _mm_storeu_ps(q__ + s__ + 4, _mm256_castps256_ps128(u5__));                \
    _mm_storeu_ps(q__ + 2*s__, _mm256_castps256_ps128(u2__));                  \
    _mm_storeu_ps(q__ + 2*s__ + 4, _mm256_castps256_ps128(u6__));              \
    _mm_storeu_ps(q__ + 3*s__, _mm256_castps256_ps128(u3__));                  \
    _mm_storeu_ps(q__ + 3*s__ + 4, _mm256_castps256_ps128(u7__));              \
    _mm_storeu_ps(q__ + 4*s__, _mm256_extractf128_ps(u0__, 1));                \
    _mm_storeu_ps(q__ + 4*s__ + 4, _mm256_extractf128_ps(u4__, 1));            \
    _mm_storeu_ps(q__ + 5*s__, _mm256_extractf128_ps(u1__, 1));                \
    _mm_storeu_ps(q__ + 5*s__ + 4, _mm256_extractf128_ps(u5__, 1));            \
    _mm_storeu_ps(q__ + 6*s__, _mm256_extractf128_ps(u2__, 1));                \
    _mm_storeu_ps(q__ + 6*s__ + 4, _mm256_extractf128_ps(u6__, 1));            \
    _mm_storeu_ps(q__ + 7*s__, _mm256_extractf128_ps(u3__, 1));                \
    _mm_storeu_ps(q__ + 7*s__ + 4, _mm256_extractf128_ps(u7__, 1));            \
  }

/* [b0..b3 a4..a7]: a blend, which runs on more ports than a shuffle */
#  define VSWAPHL(a,b) _mm256_blend_ps(a, b, 0x0F)

#  define VALIGNED(ptr) ((((uintptr_t)(ptr)) & 0xF) == 0)

#endif

#endif /* PF_AVX_FLT_H */
