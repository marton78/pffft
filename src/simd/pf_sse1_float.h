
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

/* SSE, float, 4 lanes */
#include "pf_fma_x86.h" /* PFFFT_X86_HAVE_SSE */
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(PFFFT_X86_HAVE_SSE)

#include <xmmintrin.h>
#ifdef PFFFT_X86_HAVE_FMA /* pf_fma_x86.h */
#  include <immintrin.h>
/*
  Two four-lane vectors in one register (PF_V8SF; see L::wide in
  fft/butterflies.hpp; the kernels are in the files after it): single
  precision on x86-64 where the compiler targets AVX2 and FMA, a 256-bit
  register of two vectors, SseF32x4::Wide. 32-bit x86 does not get them:
  with 8 vector registers, the kernels' 16 streams would spill.
  PFFFT_DISABLE_WIDE leaves them out.
*/
#  if defined(__AVX2__) && !defined(PFFFT_DISABLE_WIDE) && (defined(__x86_64__) || defined(_M_X64))
#    define PF_V8SF 1
#  endif
#endif

namespace {
struct SseF32x4
{
  static constexpr int  lanes          = 4;
  static constexpr bool requires_align = true;

  using Scalar = float;
  using Vec    = __m128;
  using Reg    = Vec;
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };
  static constexpr int stack_align = alignof(Vec);

  static ALWAYS_INLINE(Vec) zero() { return _mm_setzero_ps(); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm_set1_ps(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm_add_ps(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm_sub_ps(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm_mul_ps(a, b); }
  static ALWAYS_INLINE(Vec) div(Vec a, Vec b) { return _mm_div_ps(a, b); }
  static ALWAYS_INLINE(Vec) sqrt(Vec a) { return _mm_sqrt_ps(a); }
#  ifdef PFFFT_X86_HAVE_FMA
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm_fmadd_ps(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm_fnmadd_ps(a, b, c); }
#  endif
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return _mm_load_ps(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return _mm_loadu_ps(p); }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { _mm_storeu_ps(p, v); }
  static ALWAYS_INLINE(bool) aligned(const void* p) { return ((uintptr_t) p & 0xF) == 0; }
  static ALWAYS_INLINE(void) prefetch(const void* p) { _mm_prefetch((const char*) p, _MM_HINT_T0); }

  /* The second output is written first, here and in uninterleave2: in the
     other order Clang's loops get longer, with FMA that of
     cplx_finalize_reorder by 6%. */
  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const Vec l = _mm_unpacklo_ps(a, b);
    hi          = _mm_unpackhi_ps(a, b);
    lo          = l;
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    const Vec e = _mm_shuffle_ps(a, b, _MM_SHUFFLE(2, 0, 2, 0));
    odd         = _mm_shuffle_ps(a, b, _MM_SHUFFLE(3, 1, 3, 1));
    even        = e;
  }
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    _MM_TRANSPOSE4_PS(r0, r1, r2, r3);
  }

  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b)
  {
    return _mm_shuffle_ps(b, a, _MM_SHUFFLE(3, 2, 1, 0));
  }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s) { return _mm_move_ss(a, _mm_set_ss(s)); }
  static ALWAYS_INLINE(Vec) reverse(Vec a) { return _mm_shuffle_ps(a, a, _MM_SHUFFLE(0, 1, 2, 3)); }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a)
  {
    return _mm_shuffle_ps(a, a, _MM_SHUFFLE(1, 0, 3, 2));
  }

#  ifdef PF_V8SF
  struct Wide
  {
    using Vec   = __m256;
    using Index = __m256i;
    using Half  = SseF32x4::Vec;

    static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm256_add_ps(a, b); }
    static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm256_sub_ps(a, b); }
    static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm256_mul_ps(a, b); }
    static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm256_fmadd_ps(a, b, c); }
    static ALWAYS_INLINE(Vec) msub(Vec a, Vec b, Vec c) { return _mm256_fmsub_ps(a, b, c); }
    static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm256_fnmadd_ps(a, b, c); }
    /* a load, no shuffle */
    static ALWAYS_INLINE(Vec) load1(const Scalar* p) { return _mm256_broadcast_ss(p); }
    static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm256_set1_ps(s); }
    static ALWAYS_INLINE(Vec) load(const void* p) { return _mm256_loadu_ps((const Scalar*) p); }
    static ALWAYS_INLINE(void) store(void* p, Vec v) { _mm256_storeu_ps((Scalar*) p, v); }

    /* from memory a load and a vinsertf128, and to memory a store and a
       vextractf128: no shuffles between registers */
    static ALWAYS_INLINE(Vec) load2(const Half* lo, const Half* hi)
    {
      return _mm256_insertf128_ps(_mm256_castps128_ps256(*lo), *hi, 1);
    }
    static ALWAYS_INLINE(void) store2(Half* lo, Half* hi, Vec v)
    {
      *lo = _mm256_castps256_ps128(v);
      *hi = _mm256_extractf128_ps(v, 1);
    }

    static ALWAYS_INLINE(Vec) lohi(Vec a, Vec b) { return _mm256_blend_ps(a, b, 0xF0); }
    static ALWAYS_INLINE(Vec) hilo(Vec a, Vec b) { return _mm256_permute2f128_ps(a, b, 0x21); }
    static ALWAYS_INLINE(Vec) swap(Vec a) { return _mm256_permute2f128_ps(a, a, 0x01); }
    static ALWAYS_INLINE(Index) interleave_index()
    {
      return _mm256_setr_epi32(0, 4, 1, 5, 2, 6, 3, 7);
    }
    static ALWAYS_INLINE(Vec) permute(Vec v, Index i) { return _mm256_permutevar8x32_ps(v, i); }

    /* PREFETCHW (a no-op on cores without it), as an instruction of its own:
       gcc and clang make __builtin_prefetch(p, 1) a read prefetch unless the
       target has PRFCHW, which x86-64-v3 does not include. */
    static ALWAYS_INLINE(void) prefetchw(const void* p)
    {
      __asm__ __volatile__("prefetchw %0" : : "m"(*(const char*) p));
    }
    /* 32 KiB, 8 ways: AMD Zen 3 and Zen 4, Intel Skylake */
    static constexpr size_t l1_way_bytes = 4096;
  };
#  endif
};
} /* namespace */
#  define PF_OPS SseF32x4
#  ifndef PFFFT_X86_HAVE_FMA
#    define PF_OPS_ARITHMETIC PF_ARITHMETIC_NO_MADD
#  endif

/* Four floats per vector. The 256-bit registers of AVX2 are used in two other ways:
   - SseF32x4::Wide holds two of these vectors in one register, for some passes;
   - pf_avx_float.h is a backend of its own with eight lanes. */
#  define SIMD_SZ 4

#  define VARCH "SSE1"

#endif

#endif /* PF_SSE1_FLT_H */

