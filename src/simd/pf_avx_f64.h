// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for double with AVX: four lanes in one 256-bit register.

`pf_ops.h` describes the functions and members of the struct. The comments here say only what is
special about AVX.

**The alignment of the vectors.** Two alignments matter:

- The interface of pffft asks for arrays that are aligned to 32 bytes, for double on all x86 CPUs
  (`pffft_double.h`). `buffer_align` says so, and the assertions of a debug build check it.
- The type `Vec` tells the compiler which addresses its instructions must accept.

The vectors of the SSE2 backend are aligned to 16 bytes. So a release build with SSE2 also runs on
arrays that are aligned to 16 bytes, such as those from the `malloc` of glibc. A library with
runtime dispatch must not crash on such an array when it chooses AVX instead of SSE2. So in the
variants of such a library (`PFFFT_VARIANT_ID` is defined), `Vec` is aligned to 16 bytes, and not to
32. GCC, Clang and clang-cl then load and store with vmovupd. This instruction accepts any address,
and is as fast as vmovapd on aligned data. For a type that is aligned to 32 bytes, the compilers use
vmovapd, which faults if the address is no multiple of 32.

The two backends with eight lanes, `pf_avx_f32.h` and `pf_avx512_f64.h`, always align their `Vec` to
16 bytes, for the same reason.
*/

#ifndef PF_AVX_F64_H
#define PF_AVX_F64_H

#include "../pffft_config.h"
#include "pf_may_alias.h"
#include "pf_ops_settings.h"

#if defined(__AVX__)
#  include <immintrin.h>
namespace {
/// The operations for four doubles in one register.
struct AvxF64x4
{
  static constexpr int lanes = 4;

  using Scalar = double;
#ifdef PFFFT_VARIANT_ID
  using Vec __attribute__((aligned(16))) = __m256d;
  static constexpr int stack_align       = 64;  // a cache line, more than Vec asks for
#else
  using Vec                        = __m256d;
  static constexpr int stack_align = alignof(Vec);
#endif
  using Reg = Vec;

  /// A vector and its lanes. The union has the alignment of `Vec`. The attribute "packed" is there
  /// for clang-cl, which follows the ABI of Microsoft. Without the attribute, this ABI aligns the
  /// union to 32 bytes, like `__m256d`.
  union __attribute__((packed, aligned(alignof(Vec)))) PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  static constexpr int buffer_align = 32;

#if defined(__x86_64__) && defined(__AVX2__) && defined(__FMA__)
  static constexpr bool split_radix8 = true;
#endif

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return _mm256_setzero_pd(); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm256_set1_pd(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm256_add_pd(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm256_sub_pd(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm256_mul_pd(a, b); }
#ifdef __FMA__
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm256_fmadd_pd(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm256_fnmadd_pd(a, b, c); }
#endif
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return _mm256_load_pd(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return _mm256_loadu_pd(p); }
  static ALWAYS_INLINE(void) prefetch(const void* p) { _mm_prefetch(static_cast<const char*>(p), _MM_HINT_T0); }

  // two shuffles within the 128-bit halves, and two across them
  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const Vec even = _mm256_unpacklo_pd(a, b);  // a0 b0 a2 b2
    const Vec odd  = _mm256_unpackhi_pd(a, b);  // a1 b1 a3 b3
    lo             = _mm256_permute2f128_pd(even, odd, 0x20);
    hi             = _mm256_permute2f128_pd(even, odd, 0x31);
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    const Vec lo = _mm256_permute2f128_pd(a, b, 0x20);  // a0 a1 b0 b1
    const Vec hi = _mm256_permute2f128_pd(a, b, 0x31);  // a2 a3 b2 b3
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

  // a blend, not a shuffle: on CPUs of Intel, only port 5 can run shuffles, but more ports can run
  // blends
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

  // ---- Pairs of doubles ----

  // A pair of doubles is one 128-bit half of a vector. With pairs, `src/fft/steps/pair_access.hpp`
  // interleaves into memory and uninterleaves from memory without shuffles across the halves. Such
  // shuffles run only on port 5 of CPUs of Intel.
  //
  // Clang with AVX-512 uses pairs only to load, and stores whole vectors, for two reasons:
  // - Clang leaves the stores of two pairs apart: two 128-bit stores, and a shuffle that extracts
  //   the upper half. (With AVX2, Clang joins the pairs to whole vectors again.)
  // - The shuffles of AVX-512 with two inputs (vpermt2pd) make whole vectors with fewer shuffles
  //   than the pairs take.
#if defined(__clang__) && defined(__AVX512F__)
  static constexpr PairAccess pair_access = PairAccess::loads;
#else
  static constexpr PairAccess pair_access = PairAccess::loads_and_stores;
#endif
  static ALWAYS_INLINE(void) pairs(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    lo = _mm256_unpacklo_pd(a, b);
    hi = _mm256_unpackhi_pd(a, b);
  }
  static ALWAYS_INLINE(void) store_pair_lo(Scalar* p, Vec v) { _mm_store_pd(p, _mm256_castpd256_pd128(v)); }
  static ALWAYS_INLINE(void) store_pair_hi(Scalar* p, Vec v) { _mm_store_pd(p, _mm256_extractf128_pd(v, 1)); }
  static ALWAYS_INLINE(Vec) load_pairs(const Scalar* p, const Scalar* q)
  {
#ifdef PFFFT_VARIANT_ID
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(p)), _mm_loadu_pd(q), 1);
#else
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_load_pd(p)), _mm_load_pd(q), 1);
#endif
  }
};
}  // namespace
#  define PF_OPS AvxF64x4
#  ifndef __FMA__
#    define PF_OPS_ARITHMETIC PF_ARITHMETIC_NO_MADD
#  endif

#  define SIMD_SZ 4

#  define VARCH "AVX"

#endif

#endif  // PF_AVX_F64_H

