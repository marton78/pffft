// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for float with eight lanes, for x86-64 with AVX2 and FMA.

This backend comes in addition to the one with four lanes in `pf_sse1_f32.h`. Its struct is
`PF_OPS_EIGHT`, the other one is `PF_OPS`. When a program makes a setup, `make_setup()` in
`src/fft/api.hpp` decides whether the transform runs with four or with eight lanes.

`pf_ops.h` describes the functions and members of the struct. The comments here say only what is
special about AVX. In these comments, a "half" is one of the two 128-bit halves of a register. Most
shuffles of AVX work within the halves. Only a few move data from one half to the other.

`Vec` is aligned to 16 bytes, and not to 32, because the transforms accept arrays of floats that are
aligned to 16 bytes, also with four lanes. GCC, Clang and clang-cl then load and store with vmovups,
which costs nothing extra on aligned data. `pf_avx_f64.h` explains this.

If `PFFFT_DISABLE_WIDE` is defined, this backend is left out, and so are the other kernels for float
with 256-bit registers. 32-bit x86 does not have this backend either (see `PF_X86_F32_WIDE` in
`pf_ops_settings.h`).
*/

#ifndef PF_AVX_F32_H
#define PF_AVX_F32_H

#include "../pffft_config.h"
#include "pf_may_alias.h"
#include "pf_ops_settings.h"

#if defined(PF_X86_F32_WIDE)
#  include <immintrin.h>
namespace {
/// The operations for eight floats in one register.
struct AvxF32x8
{
  static constexpr int lanes = 8;

  using Scalar = float;
  using Vec __attribute__((aligned(16))) = __m256;
  using Reg = Vec;

  /// A vector and its lanes. `pf_avx_f64.h` explains the attribute "packed".
  union __attribute__((packed, aligned(16))) PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = 64;  // a cache line, more than Vec asks for

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return _mm256_setzero_ps(); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return _mm256_set1_ps(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return _mm256_add_ps(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return _mm256_sub_ps(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return _mm256_mul_ps(a, b); }
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return _mm256_fmadd_ps(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return _mm256_fnmadd_ps(a, b, c); }
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return _mm256_loadu_ps(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return _mm256_loadu_ps(p); }
  static ALWAYS_INLINE(void) prefetch(const void* p) { _mm_prefetch(static_cast<const char*>(p), _MM_HINT_T0); }

  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const Vec t0 = _mm256_unpacklo_ps(a, b);  // a0 b0 a1 b1 | a4 b4 a5 b5
    const Vec t1 = _mm256_unpackhi_ps(a, b);  // a2 b2 a3 b3 | a6 b6 a7 b7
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

  // The two halves of a result come from two different rows, l and l + 4. They meet when the
  // function loads them: vinsertf128 from memory needs no shuffle port of the CPU. Then 4x4
  // transposes within the halves are enough. That makes 16 shuffles. To load whole rows and
  // transpose them takes 24. All shuffles run on one port of the Intel CPUs, so the number matters.
  static ALWAYS_INLINE(void) load_transpose8(const Vec* v, int st, Vec& r0, Vec& r1, Vec& r2,
                                             Vec& r3, Vec& r4, Vec& r5, Vec& r6, Vec& r7)
  {
    const Scalar* p = reinterpret_cast<const Scalar*>(v);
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
  // The inverse: first the transposes within the halves, then a store for each half, without a
  // shuffle across the halves.
  //
  // The function stores the two halves of a vector in memory one directly after the other. Clang
  // joins such neighbouring stores to one store of the whole vector. In another order, Clang also
  // joins halves of two different vectors. That is bad, because the next pass loads whole vectors:
  // a load that needs the data of two stores has to wait for both.
  //
  // With `in_order`, GCC keeps this order, too.
  static ALWAYS_INLINE(void) store_transpose8(Vec* v, int st, Vec r0, Vec r1, Vec r2, Vec r3,
                                              Vec r4, Vec r5, Vec r6, Vec r7, bool in_order = false)
  {
    transpose4_in_lanes(r0, r1, r2, r3, r4, r5, r6, r7);
    store_lower_halves(v, r0, r4, in_order);
    store_lower_halves(v + st, r1, r5, in_order);
    store_lower_halves(v + 2 * st, r2, r6, in_order);
    store_lower_halves(v + 3 * st, r3, r7, in_order);
    store_upper_halves(v + 4 * st, r0, r4, in_order);
    store_upper_halves(v + 5 * st, r1, r5, in_order);
    store_upper_halves(v + 6 * st, r2, r6, in_order);
    store_upper_halves(v + 7 * st, r3, r7, in_order);
  }

  // a blend: more ports of the CPU can run blends than shuffles
  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return _mm256_blend_ps(a, b, 0x0F); }

private:
  /// Loads a vector from two places.
  /// @param lo  the 4 floats for the lower half
  /// @param hi  the 4 floats for the upper half
  /// @returns the vector
  static ALWAYS_INLINE(Vec) load_halves(const Scalar* lo, const Scalar* hi)
  {
    return _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(lo)), _mm_loadu_ps(hi), 1);
  }

  /// Stops GCC from moving stores across the call. This is no instruction. Clang does not need such
  /// help.
  static ALWAYS_INLINE(void) keep_store_order()
  {
#if defined(__GNUC__) && !defined(__clang__)
    __asm__ __volatile__("" ::: "memory");
#endif
  }

  /// Stores the lower halves of two vectors next to each other.
  /// @param v         where to store them, as one vector
  /// @param a         its lower half becomes the lower half of `*v`
  /// @param b         its lower half becomes the upper half of `*v`
  /// @param in_order  true if GCC must not move other stores across these
  static ALWAYS_INLINE(void) store_lower_halves(Vec* v, Vec a, Vec b, bool in_order)
  {
    Scalar* p = reinterpret_cast<Scalar*>(v);
    _mm_storeu_ps(p, _mm256_castps256_ps128(a));
    _mm_storeu_ps(p + 4, _mm256_castps256_ps128(b));
    if (in_order) keep_store_order();
  }

  /// Stores the upper halves of two vectors next to each other.
  /// @param v         where to store them, as one vector
  /// @param a         its upper half becomes the lower half of `*v`
  /// @param b         its upper half becomes the upper half of `*v`
  /// @param in_order  true if GCC must not move other stores across these
  static ALWAYS_INLINE(void) store_upper_halves(Vec* v, Vec a, Vec b, bool in_order)
  {
    Scalar* p = reinterpret_cast<Scalar*>(v);
    _mm_storeu_ps(p, _mm256_extractf128_ps(a, 1));
    _mm_storeu_ps(p + 4, _mm256_extractf128_ps(b, 1));
    if (in_order) keep_store_order();
  }

  /// Transposes four 4x4 matrices in place. The lower halves of `r0` to `r3` are the rows of one
  /// matrix, and their upper halves are the rows of another one. `r4` to `r7` have two more
  /// matrices in the same way.
  /// @param r0, r1, r2, r3  the first two matrices
  /// @param r4, r5, r6, r7  the other two matrices
  ///
  /// One function does all four. With a call for two matrices at a time, the loop that GCC makes of
  /// `cplx_finalize_reorder()` is longer.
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
}  // namespace
#  define PF_OPS_EIGHT AvxF32x8
#endif

#endif  // PF_AVX_F32_H
