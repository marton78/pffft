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
PF_LOCAL_TYPES_BEGIN
#if defined(__GNUC__) || defined(__clang__)
typedef __m512d v4sf __attribute__((aligned(16)));
#  define PF_STACK_ARRAY_ALIGN __attribute__((aligned(64))) /* the type no longer aligns them */
typedef union __attribute__((packed, aligned(16))) PF_MAY_ALIAS v4sf_union {
#else
typedef __m512d v4sf;
typedef union PF_MAY_ALIAS v4sf_union {
#endif
  v4sf  v;
  double f[8];
} v4sf_union;
PF_LOCAL_TYPES_END

/* 8 doubles by simd vector */
#  define SIMD_SZ 8
/* a vector per cache line: the passes are slower with prefetches than
   without (PF_PREFETCH in pffft_priv_impl.h) */
#  define PF_NO_PREFETCH

#  define VARCH "AVX512"
#  define VREQUIRES_ALIGN 1
#  define VZERO() _mm512_setzero_pd()
#  define VMUL(a,b) _mm512_mul_pd(a,b)
#  define VADD(a,b) _mm512_add_pd(a,b)
#  define VMADD(a,b,c) _mm512_fmadd_pd(a,b,c)
#  define VMSUB(a,b,c) _mm512_fnmadd_pd(a,b,c)
#  define VSUB(a,b) _mm512_sub_pd(a,b)
#  define LD_PS1(p) _mm512_set1_pd(p)
#  define VLOAD_UNALIGNED(ptr)  _mm512_loadu_pd(ptr)
#  define VLOAD_ALIGNED(ptr)    _mm512_loadu_pd(ptr)

/* lane indices of _mm512_permutex2var_pd(a, idx, b): 0-7 from a, 8-15 from b */
#  define PF_IDX8(i0, i1, i2, i3, i4, i5, i6, i7) _mm512_set_epi64(i7, i6, i5, i4, i3, i2, i1, i0)

/* out1 = [in1[0] in2[0] in1[1] in2[1] in1[2] in2[2] in1[3] in2[3]], out2 the
   same of lanes 4 to 7 */
#  define INTERLEAVE2(in1, in2, out1, out2) {                                  \
    __m512d a__ = in1, b__ = in2;                                              \
    out1 = _mm512_permutex2var_pd(a__, PF_IDX8(0, 8, 1, 9, 2, 10, 3, 11), b__);  \
    out2 = _mm512_permutex2var_pd(a__, PF_IDX8(4, 12, 5, 13, 6, 14, 7, 15), b__); \
  }
/* out1 = [in1[0] in1[2] in1[4] in1[6] in2[0] in2[2] in2[4] in2[6]], out2 the
   odd lanes */
#  define UNINTERLEAVE2(in1, in2, out1, out2) {                                \
    __m512d a__ = in1, b__ = in2;                                              \
    out1 = _mm512_permutex2var_pd(a__, PF_IDX8(0, 2, 4, 6, 8, 10, 12, 14), b__); \
    out2 = _mm512_permutex2var_pd(a__, PF_IDX8(1, 3, 5, 7, 9, 11, 13, 15), b__); \
  }

/* transposes the 8x8 matrix whose rows are r0..r7, in place: pairs of rows
   (unpack), then pairs of pairs of 128-bit lanes (permutex2var), then the
   two 256-bit halves (shuffle_f64x2) */
#  define VTRANSPOSE8(r0, r1, r2, r3, r4, r5, r6, r7) {                        \
    __m512d t0__ = _mm512_unpacklo_pd(r0, r1), t1__ = _mm512_unpackhi_pd(r0, r1); \
    __m512d t2__ = _mm512_unpacklo_pd(r2, r3), t3__ = _mm512_unpackhi_pd(r2, r3); \
    __m512d t4__ = _mm512_unpacklo_pd(r4, r5), t5__ = _mm512_unpackhi_pd(r4, r5); \
    __m512d t6__ = _mm512_unpacklo_pd(r6, r7), t7__ = _mm512_unpackhi_pd(r6, r7); \
    const __m512i lo__ = PF_IDX8(0, 1, 8, 9, 4, 5, 12, 13);                    \
    const __m512i hi__ = PF_IDX8(2, 3, 10, 11, 6, 7, 14, 15);                  \
    __m512d u0__ = _mm512_permutex2var_pd(t0__, lo__, t2__); /* columns 0, 4 of rows 0-3 */ \
    __m512d u1__ = _mm512_permutex2var_pd(t1__, lo__, t3__); /* 1, 5 */        \
    __m512d u2__ = _mm512_permutex2var_pd(t0__, hi__, t2__); /* 2, 6 */        \
    __m512d u3__ = _mm512_permutex2var_pd(t1__, hi__, t3__); /* 3, 7 */        \
    __m512d v0__ = _mm512_permutex2var_pd(t4__, lo__, t6__); /* the same of rows 4-7 */ \
    __m512d v1__ = _mm512_permutex2var_pd(t5__, lo__, t7__);                   \
    __m512d v2__ = _mm512_permutex2var_pd(t4__, hi__, t6__);                   \
    __m512d v3__ = _mm512_permutex2var_pd(t5__, hi__, t7__);                   \
    r0 = _mm512_shuffle_f64x2(u0__, v0__, 0x44);                               \
    r1 = _mm512_shuffle_f64x2(u1__, v1__, 0x44);                               \
    r2 = _mm512_shuffle_f64x2(u2__, v2__, 0x44);                               \
    r3 = _mm512_shuffle_f64x2(u3__, v3__, 0x44);                               \
    r4 = _mm512_shuffle_f64x2(u0__, v0__, 0xEE);                               \
    r5 = _mm512_shuffle_f64x2(u1__, v1__, 0xEE);                               \
    r6 = _mm512_shuffle_f64x2(u2__, v2__, 0xEE);                               \
    r7 = _mm512_shuffle_f64x2(u3__, v3__, 0xEE);                               \
  }

/* [b0..b3 a4..a7] */
#  define VSWAPHL(a,b) _mm512_mask_blend_pd(0x0F, a, b)

#  define VALIGNED(ptr) ((((uintptr_t)(ptr)) & 0x1F) == 0)

#endif

#endif /* PF_AVX512_DBL_H */
