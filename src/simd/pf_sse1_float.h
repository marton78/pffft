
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

#ifndef PF_SSE1_FLT_H
#define PF_SSE1_FLT_H

/*
  SSE1 support macros
*/
#include "pf_fma_x86.h" /* PFFFT_X86_HAVE_SSE */
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(PFFFT_X86_HAVE_SSE)

#include <xmmintrin.h>
typedef __m128 v4sf;

/* 4 floats by simd vector -- this is pretty much hardcoded in the preprocess/finalize functions
 *  anyway so you will have to work if you want to enable AVX with its 256-bit vectors. */
#  define SIMD_SZ 4

typedef union v4sf_union {
  v4sf  v;
  float f[SIMD_SZ];
} v4sf_union;

#  define VARCH "SSE1"
#  define VREQUIRES_ALIGN 1
#  define VZERO() _mm_setzero_ps()
#  define VMUL(a,b) _mm_mul_ps(a,b)
#  define VADD(a,b) _mm_add_ps(a,b)
/* see pf_fma_x86.h for why this is not just defined(__FMA__) */
#ifdef PFFFT_X86_HAVE_FMA
#  include <immintrin.h>
#  define VMADD(a,b,c) _mm_fmadd_ps(a,b,c)
#  define VMSUB(a,b,c) _mm_fnmadd_ps(a,b,c)
#else
#  define VMADD(a,b,c) _mm_add_ps(_mm_mul_ps(a,b), c)
#  define VMSUB(a,b,c) _mm_sub_ps(c, _mm_mul_ps(a,b))
#endif
#  define VSUB(a,b) _mm_sub_ps(a,b)
#  define LD_PS1(p) _mm_set1_ps(p)
#  define VLOAD_UNALIGNED(ptr)  _mm_loadu_ps(ptr)
#  define VLOAD_ALIGNED(ptr)    _mm_load_ps(ptr)
#  define VSTORE_UNALIGNED(ptr, v) _mm_storeu_ps(ptr, v)
#  define VDIV(a,b) _mm_div_ps(a,b)
#  define VSQRT(a) _mm_sqrt_ps(a)

#  define INTERLEAVE2(in1, in2, out1, out2) { v4sf tmp__ = _mm_unpacklo_ps(in1, in2); out2 = _mm_unpackhi_ps(in1, in2); out1 = tmp__; }
#  define UNINTERLEAVE2(in1, in2, out1, out2) { v4sf tmp__ = _mm_shuffle_ps(in1, in2, _MM_SHUFFLE(2,0,2,0)); out2 = _mm_shuffle_ps(in1, in2, _MM_SHUFFLE(3,1,3,1)); out1 = tmp__; }
#  define VTRANSPOSE4(x0,x1,x2,x3) _MM_TRANSPOSE4_PS(x0,x1,x2,x3)
#  define VSWAPHL(a,b) _mm_shuffle_ps(b, a, _MM_SHUFFLE(3,2,1,0))

/* a with lane 0 replaced by the scalar f */
#  define VSET_LANE0(a,f) _mm_move_ss(a, _mm_set_ss(f))

/* reverse/flip all floats */
#  define VREV_S(a)    _mm_shuffle_ps(a, a, _MM_SHUFFLE(0,1,2,3))
/* reverse/flip complex floats */
#  define VREV_C(a)    _mm_shuffle_ps(a, a, _MM_SHUFFLE(1,0,3,2))

#  define VALIGNED(ptr) ((((uintptr_t)(ptr)) & 0xF) == 0)

/*
  Two four-lane vectors in one register (PF_V8SF; see PF_WIDE in
  pffft_priv_impl.h, which holds the kernels): single precision on x86-64
  where the compiler targets AVX2 and FMA, a 256-bit register of two v4sf.
  32-bit x86 does not get them: with 8 vector registers, the kernels' 16
  streams would spill. PFFFT_DISABLE_WIDE leaves them out. A backend that
  defines PF_V8SF provides:
  - v8sf, the register [lo | hi] of two v4sf; v8si, a vector of 8 int32
    indices for YIL;
  - YADD, YSUB, YMUL; YFMADD(a, b, c) = a*b + c, YFMSUB(a, b, c) = a*b - c
    and YFNMADD(a, b, c) = c - a*b, each rounded once;
  - YSET1(p), *p in every lane, loaded from memory; YSPLAT(f), f in every
    lane;
  - YLOAD(p) and YSTORE(p, v), both vectors at p (unaligned); YCOMBINE(lo,
    hi) of two v4sf values, YLO(v) and YHI(v), the halves as v4sf;
  - YLOHI(a, b) = [a.lo | b.hi], YSWAP(a) = [a.hi | a.lo], YHILO(a, b) =
    [a.hi | b.lo];
  - YIL_IDX, the indices for YIL(v, idx), which takes [re | im] of four
    complex numbers to the order INTERLEAVE2(re, im) gives [lo | hi];
  - YPREFETCHW(p), a prefetch of the cache line at p for writing, and
    Y_L1_WAY_BYTES, the bytes of one way of the L1 data cache of the cores
    whose 256-bit stores need it (see passf8_loop_ps); not with MSVC.
*/
#if defined(PFFFT_X86_HAVE_FMA) && defined(__AVX2__) && !defined(PFFFT_DISABLE_WIDE) && \
    (defined(__x86_64__) || defined(_M_X64))
#  define PF_V8SF 1
typedef __m256 v8sf;
typedef __m256i v8si;
#  define YMUL(a, b) _mm256_mul_ps(a, b)
#  define YADD(a, b) _mm256_add_ps(a, b)
#  define YSUB(a, b) _mm256_sub_ps(a, b)
#  define YFMADD(a, b, c) _mm256_fmadd_ps(a, b, c)
#  define YFMSUB(a, b, c) _mm256_fmsub_ps(a, b, c)
#  define YFNMADD(a, b, c) _mm256_fnmadd_ps(a, b, c)
#  define YSET1(p) _mm256_broadcast_ss(p) /* from memory: a load, no shuffle */
#  define YSPLAT(f) _mm256_set1_ps(f)
#  define YLOAD(p) _mm256_loadu_ps((const float *)(p))
#  define YSTORE(p, v) _mm256_storeu_ps((float *)(p), v)
/* from memory, YCOMBINE(*lo, *hi) is a load and a vinsertf128, and YLO, YHI
   to memory a store and a vextractf128: no shuffles between registers */
#  define YCOMBINE(lo, hi) _mm256_insertf128_ps(_mm256_castps128_ps256(lo), hi, 1)
#  define YLO(v) _mm256_castps256_ps128(v)
#  define YHI(v) _mm256_extractf128_ps(v, 1)
#  define YLOHI(a, b) _mm256_blend_ps(a, b, 0xF0)
#  define YSWAP(a) _mm256_permute2f128_ps(a, a, 0x01)
#  define YHILO(a, b) _mm256_permute2f128_ps(a, b, 0x21)
#  define YIL_IDX _mm256_setr_epi32(0, 4, 1, 5, 2, 6, 3, 7)
#  define YIL(v, idx) _mm256_permutevar8x32_ps(v, idx)
/* PREFETCHW (a no-op on cores without it), as an instruction of its own:
   gcc and clang make __builtin_prefetch(p, 1) a read prefetch unless the
   target has PRFCHW, which x86-64-v3 does not include. Not with MSVC: built
   with it, the radix-8 [re | im] pass with a prefetching copy of its loop
   was slower even where the prefetches did not run (on an EPYC 9V45 with
   x86-64-v3, complex N = 160 by 8 to 14%, N = 65536 to 2^20 by 1.3 to
   2.7%), more than they gained at the aliased strides on Zen 4 (0.1 to
   2.2% on an EPYC 9V74). */
#  if !defined(_MSC_VER) || defined(__clang__)
#    define YPREFETCHW(p) __asm__ __volatile__("prefetchw %0" : : "m"(*(const char *)(p)))
/* 32 KiB, 8 ways: AMD Zen 3 and Zen 4, Intel Skylake */
#    define Y_L1_WAY_BYTES 4096
#  endif
#endif

#endif

#endif /* PF_SSE1_FLT_H */

