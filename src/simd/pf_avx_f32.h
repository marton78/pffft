// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for float with eight lanes, for x86-64 with AVX2 and FMA.

This backend comes in addition to the one with four lanes in `pf_sse1_f32.h`. Its struct is
`PF_OPS_EIGHT`, the other one is `PF_OPS`. When a program makes a setup, `make_setup()` in
`src/fft/api.hpp` decides whether the transform runs with four or with eight lanes. Complex and real
transforms can have eight.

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

  static constexpr bool real_transforms  = true;  // the functions for steps_real8.hpp
  static constexpr bool split_transforms = true;  // gather_transpose8()
  static constexpr bool split_radix8     = true;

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
  //
  // With From1, v points to row 1. The function does not read row 0, and sets lane 0 of the results
  // to 0. Row 0 can be outside the array, so the function does not compute its address either.
  template <bool From1 = false>
  static ALWAYS_INLINE(void) load_transpose8(const Vec* v, int st, Vec& r0, Vec& r1, Vec& r2,
                                             Vec& r3, Vec& r4, Vec& r5, Vec& r6, Vec& r7)
  {
    const int     s = 8 * st;
    const Scalar* p = reinterpret_cast<const Scalar*>(v) + (From1 ? 0 : s);  // row 1
    r0              = From1 ? load_upper_half(p + 3 * s) : load_halves(p - s, p + 3 * s);
    r1              = load_halves(p, p + 4 * s);
    r2              = load_halves(p + s, p + 5 * s);
    r3              = load_halves(p + 2 * s, p + 6 * s);
    r4 = From1 ? load_upper_half(p + 3 * s + 4) : load_halves(p - s + 4, p + 3 * s + 4);
    r5 = load_halves(p + 4, p + 4 * s + 4);
    r6 = load_halves(p + s + 4, p + 5 * s + 4);
    r7 = load_halves(p + 2 * s + 4, p + 6 * s + 4);
    transpose4_in_lanes(r0, r1, r2, r3, r4, r5, r6, r7);
  }

  // The same loads and shuffles, for rows anywhere in memory.
  static ALWAYS_INLINE(void) gather_transpose8(const Vec* const* row, int part, Vec& r0, Vec& r1,
                                               Vec& r2, Vec& r3, Vec& r4, Vec& r5, Vec& r6, Vec& r7)
  {
    const auto at = [&](int k) ALWAYS_INLINE_LAMBDA {
      return reinterpret_cast<const Scalar*>(row[k] + part);
    };
    r0 = load_halves(at(0), at(4));
    r1 = load_halves(at(1), at(5));
    r2 = load_halves(at(2), at(6));
    r3 = load_halves(at(3), at(7));
    r4 = load_halves(at(0) + 4, at(4) + 4);
    r5 = load_halves(at(1) + 4, at(5) + 4);
    r6 = load_halves(at(2) + 4, at(6) + 4);
    r7 = load_halves(at(3) + 4, at(7) + 4);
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
  // With `in_order`, GCC keeps this order, too. With From1, v points to row 1, and the function does
  // not write row 0.
  template <bool From1 = false>
  static ALWAYS_INLINE(void) store_transpose8(Vec* v, int st, Vec r0, Vec r1, Vec r2, Vec r3,
                                              Vec r4, Vec r5, Vec r6, Vec r7, bool in_order = false)
  {
    transpose4_in_lanes(r0, r1, r2, r3, r4, r5, r6, r7);
    Vec* const row1 = From1 ? v : v + st;
    if (!From1) store_lower_halves(v, r0, r4, in_order);
    store_lower_halves(row1, r1, r5, in_order);
    store_lower_halves(row1 + st, r2, r6, in_order);
    store_lower_halves(row1 + 2 * st, r3, r7, in_order);
    store_upper_halves(row1 + 3 * st, r0, r4, in_order);
    store_upper_halves(row1 + 4 * st, r1, r5, in_order);
    store_upper_halves(row1 + 5 * st, r2, r6, in_order);
    store_upper_halves(row1 + 6 * st, r3, r7, in_order);
  }

  // a blend: more ports of the CPU can run blends than shuffles
  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return _mm256_blend_ps(a, b, 0x0F); }

  template <bool From1, class Block> static ALWAYS_INLINE(void) load_block8(const Vec* p, Block& b)
  {
    load_transpose8<From1>(p, 2, b.r0, b.r1, b.r2, b.r3, b.r4, b.r5, b.r6, b.r7);
    load_transpose8<From1>(p + 1, 2, b.i0, b.i1, b.i2, b.i3, b.i4, b.i5, b.i6, b.i7);
  }
  template <bool From1, class Block> static ALWAYS_INLINE(void) store_block8(Vec* p, const Block& b)
  {
    store_transpose8<From1>(p, 2, b.r0, b.r1, b.r2, b.r3, b.r4, b.r5, b.r6, b.r7, true);
    store_transpose8<From1>(p + 1, 2, b.i0, b.i1, b.i2, b.i3, b.i4, b.i5, b.i6, b.i7, false);
  }

  // This backend does not use the parameter Group, which chooses registers on RISC-V.
  //
  // With Whole, GCC stores whole vectors. That takes two more shuffles and half as many stores. It
  // suits a loop that only moves numbers (`zreorder()`). After finalize, the halves are faster on
  // Intel CPUs. Clang chooses between the two itself. The shuffles are those for integers, because
  // Intel CPUs from Ice Lake on can run two of them at a time.
  template <int Group, bool Reversed, bool Whole = false>
  static ALWAYS_INLINE(void) store_pairs(Scalar* p, Vec a, Vec b)
  {
    if (Whole && !clang) store_whole_pairs<Reversed>(p, a, b);
    else if (Reversed) store_reversed_pairs<false>(p, a, b);
    else {
      const Vec t0 = _mm256_unpacklo_ps(a, b);  // a0 b0 a1 b1 | a4 b4 a5 b5
      const Vec t1 = _mm256_unpackhi_ps(a, b);  // a2 b2 a3 b3 | a6 b6 a7 b7
      _mm_storeu_ps(p, _mm256_castps256_ps128(t0));
      _mm_storeu_ps(p + 4, _mm256_castps256_ps128(t1));
      _mm_storeu_ps(p + 8, _mm256_extractf128_ps(t0, 1));
      _mm_storeu_ps(p + 12, _mm256_extractf128_ps(t1, 1));
    }
  }
  template <int Group> static ALWAYS_INLINE(void) store_pairs_from1(Scalar* p, Vec a, Vec b)
  {
    store_reversed_pairs<true>(p, a, b);
  }
  // As in load_transpose8(), the halves of the two rows meet when they are loaded. Then two
  // shuffles are enough, in both orders.
  template <bool Reversed> static ALWAYS_INLINE(void) load_pairs(const Scalar* p, Vec& a, Vec& b)
  {
    if (Reversed) take_reversed_pairs(load_halves(p + 12, p + 4), p, a, b);
    else {
      const Vec x = load_halves(p, p + 8);
      const Vec y = load_halves(p + 4, p + 12);
      a           = _mm256_shuffle_ps(x, y, _MM_SHUFFLE(2, 0, 2, 0));
      b           = _mm256_shuffle_ps(x, y, _MM_SHUFFLE(3, 1, 3, 1));
    }
  }
  static ALWAYS_INLINE(void) load_pairs_from1(const Scalar* p, Vec& a, Vec& b)
  {
    const __m128 pair1 = _mm_loadl_pi(_mm_setzero_ps(), reinterpret_cast<const __m64*>(p + 12));
    take_reversed_pairs(_mm256_insertf128_ps(_mm256_castps128_ps256(pair1), _mm_loadu_ps(p + 4), 1),
                        p, a, b);
  }

  static ALWAYS_INLINE(Vec) shift_in(Vec a, Scalar s)
  {
    const Vec x = _mm256_blend_ps(a, _mm256_castps128_ps256(_mm_set_ss(s)), 1);
    return _mm256_permutevar8x32_ps(x, _mm256_setr_epi32(1, 2, 3, 4, 5, 6, 7, 0));
  }

private:
#  if defined(__clang__)
  static constexpr bool clang = true;
#  else
  static constexpr bool clang = false;
#  endif

  /// `store_pairs()` with two stores of whole vectors.
  /// @tparam Reversed  whether the pair 7 comes first
  /// @param p          the address for the first pair
  /// @param a, b       the vectors
  template <bool Reversed> static ALWAYS_INLINE(void) store_whole_pairs(Scalar* p, Vec a, Vec b)
  {
    const __m256i ai = _mm256_castps_si256(a), bi = _mm256_castps_si256(b);
    __m256i       x, y;
    if (Reversed) {
      // a shift and a blend instead of a shuffle, as in store_reversed_pairs()
      const __m256i even = _mm256_blend_epi32(ai, _mm256_slli_epi64(bi, 32), 0xAA);
      const __m256i odd  = _mm256_blend_epi32(_mm256_srli_epi64(ai, 32), bi, 0xAA);
      x                  = _mm256_unpackhi_epi64(odd, even);  // the pairs 3 2 | 7 6
      y                  = _mm256_unpacklo_epi64(odd, even);  // the pairs 1 0 | 5 4
    } else {
      x = _mm256_unpacklo_epi32(ai, bi);  // the pairs 0 1 | 4 5
      y = _mm256_unpackhi_epi32(ai, bi);  // the pairs 2 3 | 6 7
    }
    const __m256i lower = _mm256_inserti128_si256(x, _mm256_castsi256_si128(y), 1);
    const __m256i upper = _mm256_permute2x128_si256(x, y, 0x31);
    _mm256_storeu_ps(p, _mm256_castsi256_ps(Reversed ? upper : lower));
    _mm256_storeu_ps(p + 8, _mm256_castsi256_ps(Reversed ? lower : upper));
  }

  /// Stores the pairs [a7 b7], [a6 b6], ... `store_pairs()` and `store_pairs_from1()` have this
  /// code.
  /// @tparam From1  if true, the function does not store the pair [a0 b0]
  /// @param p       the address for the pair [a7 b7]
  /// @param a, b    the vectors
  template <bool From1>
  static ALWAYS_INLINE(void) store_reversed_pairs(Scalar* p, Vec a, Vec b)
  {
    // The pairs 0 2 | 4 6 and 1 3 | 5 7. A shift and a blend make them without a shuffle, because
    // more ports of the CPU can run shifts and blends.
    const __m256i b_up   = _mm256_slli_epi64(_mm256_castps_si256(b), 32);
    const __m256i a_down = _mm256_srli_epi64(_mm256_castps_si256(a), 32);
    const __m256d even   = _mm256_castps_pd(_mm256_blend_ps(a, _mm256_castsi256_ps(b_up), 0xAA));
    const __m256d odd    = _mm256_castps_pd(_mm256_blend_ps(_mm256_castsi256_ps(a_down), b, 0xAA));

    const Vec hi = _mm256_castpd_ps(_mm256_unpackhi_pd(odd, even));  // the pairs 3 2 | 7 6
    const Vec lo = _mm256_castpd_ps(_mm256_unpacklo_pd(odd, even));  // the pairs 1 0 | 5 4
    _mm_storeu_ps(p, _mm256_extractf128_ps(hi, 1));
    _mm_storeu_ps(p + 4, _mm256_extractf128_ps(lo, 1));
    _mm_storeu_ps(p + 8, _mm256_castps256_ps128(hi));
    if (From1)
      _mm_storel_pi(reinterpret_cast<__m64*>(p + 12), _mm256_castps256_ps128(lo));
    else _mm_storeu_ps(p + 12, _mm256_castps256_ps128(lo));
  }
  /// The second part of `load_pairs<true>()` and `load_pairs_from1()`.
  /// @param x     the pairs 1 0 | 5 4
  /// @param p     the address of the pair 7. The function loads the pairs 3 2 | 7 6.
  /// @param a, b  get the first and the second scalars of the pairs
  static ALWAYS_INLINE(void) take_reversed_pairs(Vec x, const Scalar* p, Vec& a, Vec& b)
  {
    const Vec y = load_halves(p + 8, p);
    a           = _mm256_shuffle_ps(x, y, _MM_SHUFFLE(0, 2, 0, 2));
    b           = _mm256_shuffle_ps(x, y, _MM_SHUFFLE(1, 3, 1, 3));
  }

  /// Loads a vector from two places.
  /// @param lo  the 4 floats for the lower half
  /// @param hi  the 4 floats for the upper half
  /// @returns the vector
  static ALWAYS_INLINE(Vec) load_halves(const Scalar* lo, const Scalar* hi)
  {
    return _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(lo)), _mm_loadu_ps(hi), 1);
  }

  /// Loads the upper half of a vector. The lower half is 0.
  /// @param hi  the 4 floats for the upper half
  /// @returns the vector
  static ALWAYS_INLINE(Vec) load_upper_half(const Scalar* hi)
  {
    return _mm256_insertf128_ps(zero(), _mm_loadu_ps(hi), 1);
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
