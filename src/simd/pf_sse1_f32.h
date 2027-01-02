// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for float on x86: four lanes in one SSE register of 128 bits.

`pf_ops.h` describes the functions and members of the struct. The comments here say only what is
special about SSE.

If the compiler may use AVX2 and FMA, float also uses the 256-bit registers of AVX2, in two ways:

- The struct `SseF32x4::Wide` in this file holds two vectors of four lanes in one register. Some
  passes use `Wide`, see `src/fft/passes/butterflies.hpp`.
- `pf_avx_f32.h` is another backend, with eight lanes.
*/

#ifndef PF_SSE1_F32_H
#define PF_SSE1_F32_H

#include "../pffft_config.h"
#include "pf_may_alias.h"
#include "pf_ops_settings.h"

#if defined(__SSE__)
#  include <cstddef>
#  include <xmmintrin.h>
#  ifdef __FMA__
#    include <immintrin.h>
#  endif

namespace {
/// The operations for four floats in one register.
struct SseF32x4
{
  static constexpr int lanes = 4;

  using Scalar = float;
  using Vec    = __m128;
  using Reg    = Vec;

  /// A vector and its lanes.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = alignof(Vec);

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return _mm_setzero_ps(); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm_set1_ps(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm_add_ps(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm_sub_ps(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm_mul_ps(a, b); }
  static ALWAYS_INLINE(Vec) div(Vec a, Vec b) { return _mm_div_ps(a, b); }
  static ALWAYS_INLINE(Vec) sqrt(Vec a) { return _mm_sqrt_ps(a); }
#  ifdef __FMA__
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm_fmadd_ps(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm_fnmadd_ps(a, b, c); }
#  endif
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return _mm_load_ps(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return _mm_loadu_ps(p); }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { _mm_storeu_ps(p, v); }
  static ALWAYS_INLINE(void) prefetch(const void* p) { _mm_prefetch(static_cast<const char*>(p), _MM_HINT_T0); }

  // The function computes and writes the upper half first, and uninterleave2() writes the odd lanes
  // first. In the other order, some loops that Clang makes are longer, such as the loop of
  // cplx_finalize_reorder() with FMA.
  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const Vec h = _mm_unpackhi_ps(a, b), l = _mm_unpacklo_ps(a, b);
    hi          = h;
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

#  ifdef PF_X86_F32_WIDE
  /// The operations for two vectors of four lanes in one 256-bit register (`L::has_wide` in
  /// `src/fft/layout.hpp`). `pf_ops.h` describes its functions, in the section on the struct
  /// `Wide`.
  struct Wide
  {
    using Vec   = __m256;
    using Index = __m256i;
    using Half  = SseF32x4::Vec;  // one of the two vectors

    static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm256_add_ps(a, b); }
    static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm256_sub_ps(a, b); }
    static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm256_mul_ps(a, b); }
    static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm256_fmadd_ps(a, b, c); }
    static ALWAYS_INLINE(Vec) msub(Vec a, Vec b, Vec c) { return _mm256_fmsub_ps(a, b, c); }
    static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm256_fnmadd_ps(a, b, c); }
    // This is a load, and needs no shuffle.
    static ALWAYS_INLINE(Vec) load1(const Scalar* p) { return _mm256_broadcast_ss(p); }
    static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm256_set1_ps(s); }
    static ALWAYS_INLINE(Vec) load(const void* p) { return _mm256_loadu_ps(static_cast<const Scalar*>(p)); }
    static ALWAYS_INLINE(void) store(void* p, Vec v) { _mm256_storeu_ps(static_cast<Scalar*>(p), v); }

    // These are a load and a vinsertf128 from memory, and a store and a vextractf128 to memory. So
    // there are no shuffles between registers.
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

    // This is the instruction PREFETCHW, which does nothing on CPUs that do not have it. It is
    // inline assembly, because `__builtin_prefetch` cannot replace it: if the target does not have
    // PRFCHW, GCC and Clang only make a prefetch for reading. The target x86-64-v3 does not include
    // PRFCHW.
    static ALWAYS_INLINE(void) prefetchw(const void* p)
    {
      __asm__ __volatile__("prefetchw %0" : : "m"(*static_cast<const char*>(p)));
    }
    // 32 KiB with 8 ways: AMD Zen 3 and Zen 4, Intel Skylake
    static constexpr size_t l1_way_bytes = 4096;
  };
#  endif
};
}  // namespace
#  define PF_OPS SseF32x4
#  ifndef __FMA__
#    define PF_OPS_ARITHMETIC PF_ARITHMETIC_NO_MADD
#  endif

#  define SIMD_SZ 4

#  define VARCH "SSE1"

#endif

#endif  // PF_SSE1_F32_H

