// Copyright (c) 2026 Marton Danoczy
// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for float with WebAssembly SIMD: four lanes in one vector of 128 bits.

`pf_ops.h` describes the functions and members of the struct. The comments here say only what is
special about WebAssembly.

`Vec` is aligned to 4 bytes, and so must be the arrays of a transform (`buffer_align`). The loads
and stores of WebAssembly accept any address, so the transforms accept every array of floats. But
the type `v128_t` of the compiler is aligned to 16 bytes, and a compiler may rely on the alignment
of a type. So a pointer to `v128_t` must not point into such an array.
*/

#ifndef PF_WASM_F32_H
#define PF_WASM_F32_H

#include "../pffft_config.h"
#include "pf_may_alias.h"

#if defined(__wasm_simd128__)
#  include <wasm_simd128.h>
namespace {
/// The operations for four floats in one vector.
struct WasmF32x4
{
  static constexpr int lanes = 4;

  using Scalar = float;
  using Reg    = v128_t;
  using Vec __attribute__((aligned(4))) = v128_t;

  /// A vector and its lanes.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = alignof(Reg);

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return wasm_f32x4_splat(0); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return wasm_f32x4_splat(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return wasm_f32x4_add(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return wasm_f32x4_sub(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return wasm_f32x4_mul(a, b); }
// Relaxed SIMD has a multiply-add. The engine that runs the program chooses whether it rounds once
// or twice. Without relaxed SIMD, these are two operations.
#  ifdef __wasm_relaxed_simd__
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return wasm_f32x4_relaxed_madd(a, b, c); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return wasm_f32x4_relaxed_nmadd(a, b, c); }
#  else
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return add(c, mul(a, b)); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return sub(c, mul(a, b)); }
#  endif
  static ALWAYS_INLINE(Vec) div(Vec a, Vec b) { return wasm_f32x4_div(a, b); }
  static ALWAYS_INLINE(Vec) sqrt(Vec a) { return wasm_f32x4_sqrt(a); }

  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return wasm_v128_load(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return wasm_v128_load(p); }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { wasm_v128_store(p, v); }

  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    lo = wasm_i32x4_shuffle(a, b, 0, 4, 1, 5);
    hi = wasm_i32x4_shuffle(a, b, 2, 6, 3, 7);
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    even = wasm_i32x4_shuffle(a, b, 0, 2, 4, 6);
    odd  = wasm_i32x4_shuffle(a, b, 1, 3, 5, 7);
  }
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    const Vec t0lo = wasm_i32x4_shuffle(r0, r2, 0, 4, 1, 5);
    const Vec t0hi = wasm_i32x4_shuffle(r0, r2, 2, 6, 3, 7);
    const Vec t1lo = wasm_i32x4_shuffle(r1, r3, 0, 4, 1, 5);
    const Vec t1hi = wasm_i32x4_shuffle(r1, r3, 2, 6, 3, 7);
    r0             = wasm_i32x4_shuffle(t0lo, t1lo, 0, 4, 1, 5);
    r1             = wasm_i32x4_shuffle(t0lo, t1lo, 2, 6, 3, 7);
    r2             = wasm_i32x4_shuffle(t0hi, t1hi, 0, 4, 1, 5);
    r3             = wasm_i32x4_shuffle(t0hi, t1hi, 2, 6, 3, 7);
  }

  // Clang does not optimise the intrinsic wasm_i32x4_shuffle. With this intrinsic here, Clang
  // unrolls loops of zreorder(), and they become longer.
  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return __builtin_shufflevector(b, a, 0, 1, 6, 7); }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s) { return wasm_f32x4_replace_lane(a, 0, s); }
  static ALWAYS_INLINE(Vec) reverse(Vec a) { return wasm_i32x4_shuffle(a, a, 3, 2, 1, 0); }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a) { return wasm_i64x2_shuffle(a, a, 1, 0); }
};
}  // namespace
#  define PF_OPS WasmF32x4

#  define SIMD_SZ 4

#  define VARCH "WASM-SIMD"

#endif

#endif  // PF_WASM_F32_H
