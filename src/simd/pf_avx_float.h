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

#ifndef PF_AVX_FLT_H
#define PF_AVX_FLT_H

/*
  Prototype: single precision with 8 floats per vector (AVX2 + FMA), opt-in
  with PFFFT_WIDE_LAYOUT. The layout of the transforms' internal arrays
  then differs from the four-lane one (so does the unordered output of
  pffft_transform), the minimum lengths double, and only the complex
  transform is supported. pffft.c sets PF_AVX_FLOAT_8 for its own copy;
  other users of pf_float.h keep four lanes.
*/
#include "pf_fma_x86.h"
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(PF_AVX_FLOAT_8) && defined(__AVX2__) && \
    defined(PFFFT_X86_HAVE_FMA)
#include <immintrin.h>
typedef __m256 v4sf;

#  define SIMD_SZ 8

typedef union v4sf_union {
  v4sf  v;
  float f[SIMD_SZ];
} v4sf_union;

#  define VARCH "AVX2-8"
#  define VREQUIRES_ALIGN 1
#  define VZERO() _mm256_setzero_ps()
#  define VMUL(a,b) _mm256_mul_ps(a,b)
#  define VADD(a,b) _mm256_add_ps(a,b)
#  define VMADD(a,b,c) _mm256_fmadd_ps(a,b,c)
#  define VMSUB(a,b,c) _mm256_fnmadd_ps(a,b,c)
#  define VSUB(a,b) _mm256_sub_ps(a,b)
#  define LD_PS1(p) _mm256_set1_ps(p)
#  define VLOAD_UNALIGNED(ptr)  _mm256_loadu_ps(ptr)
#  define VLOAD_ALIGNED(ptr)    _mm256_load_ps(ptr)
#  define VSTORE_UNALIGNED(ptr, v) _mm256_storeu_ps(ptr, v)
#  define VDIV(a,b) _mm256_div_ps(a,b)
#  define VSQRT(a) _mm256_sqrt_ps(a)

/* out1 = [a0 b0 a1 b1 a2 b2 a3 b3], out2 = [a4 b4 .. a7 b7] */
#  define INTERLEAVE2(in1, in2, out1, out2) {                                  \
    __m256 lo__ = _mm256_unpacklo_ps(in1, in2); /* a0 b0 a1 b1 | a4 b4 a5 b5 */ \
    __m256 hi__ = _mm256_unpackhi_ps(in1, in2); /* a2 b2 a3 b3 | a6 b6 a7 b7 */ \
    out1 = _mm256_permute2f128_ps(lo__, hi__, 0x20);                           \
    out2 = _mm256_permute2f128_ps(lo__, hi__, 0x31);                           \
  }
/* out1 = [in1[0] in1[2] in1[4] in1[6] in2[0] in2[2] in2[4] in2[6]], out2 the odd ones */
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

/* [b0..b3 a4..a7] */
#  define VSWAPHL(a,b) _mm256_blend_ps(a, b, 0x0F)
/* a with lane 0 replaced by the scalar f */
#  define VSET_LANE0(a,f) _mm256_blend_ps(a, _mm256_castps128_ps256(_mm_set_ss(f)), 0x1)

#  define VALIGNED(ptr) ((((uintptr_t)(ptr)) & 0x1F) == 0)

#endif

#endif /* PF_AVX_FLT_H */
