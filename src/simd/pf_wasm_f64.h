// Copyright (c) 2026 Marton Danoczy
// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for double with WebAssembly SIMD: four lanes in two vectors of 128 bits.

`pf_ops.h` describes the functions and members of the struct. The arithmetic works on one vector of
128 bits at a time, by the functions whose names start with `half_`. `pf_ops.h` says why, at
`PF_ARITHMETIC_HALVES`.
*/

#ifndef PF_WASM_F64_H
#define PF_WASM_F64_H

#include "../pffft_config.h"
#include "pf_may_alias.h"
#include "pf_ops_settings.h"

#if defined(__wasm_simd128__)
#  include <wasm_simd128.h>
namespace {
/// The operations for four doubles in two vectors of 128 bits.
struct WasmF64x4
{
  static constexpr int lanes = 4;

  using Scalar = double;

  /// The lanes 0 and 1 are in `lo`, the lanes 2 and 3 in `hi`.
  struct PF_MAY_ALIAS Vec
  {
    v128_t lo, hi;
  };
  using Reg = Vec;

  /// A vector and its lanes.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = alignof(Vec);

  // The comment at the top of `pf_ops.h` describes each of the functions below. Those that start
  // with `half_` are the arithmetic for one vector of 128 bits.
  static ALWAYS_INLINE(v128_t) half_set1(Scalar s) { return wasm_f64x2_splat(s); }
  static ALWAYS_INLINE(v128_t) half_add(v128_t a, v128_t b) { return wasm_f64x2_add(a, b); }
  static ALWAYS_INLINE(v128_t) half_sub(v128_t a, v128_t b) { return wasm_f64x2_sub(a, b); }
  static ALWAYS_INLINE(v128_t) half_mul(v128_t a, v128_t b) { return wasm_f64x2_mul(a, b); }
// with or without a multiply-add, as in pf_wasm_f32.h
#  ifdef __wasm_relaxed_simd__
  static ALWAYS_INLINE(v128_t) half_madd(v128_t a, v128_t b, v128_t c)
  {
    return wasm_f64x2_relaxed_madd(a, b, c);
  }
  static ALWAYS_INLINE(v128_t) half_nmadd(v128_t a, v128_t b, v128_t c)
  {
    return wasm_f64x2_relaxed_nmadd(a, b, c);
  }
#  else
  static ALWAYS_INLINE(v128_t) half_madd(v128_t a, v128_t b, v128_t c)
  {
    return half_add(c, half_mul(a, b));
  }
  static ALWAYS_INLINE(v128_t) half_nmadd(v128_t a, v128_t b, v128_t c)
  {
    return half_sub(c, half_mul(a, b));
  }
#  endif
  static ALWAYS_INLINE(Vec) load(const Scalar* p)
  {
    return {wasm_v128_load(p), wasm_v128_load(p + 2)};
  }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return load(p); }

  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    lo = {wasm_i64x2_shuffle(a.lo, b.lo, 0, 2), wasm_i64x2_shuffle(a.lo, b.lo, 1, 3)};
    hi = {wasm_i64x2_shuffle(a.hi, b.hi, 0, 2), wasm_i64x2_shuffle(a.hi, b.hi, 1, 3)};
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    even = {wasm_i64x2_shuffle(a.lo, a.hi, 0, 2), wasm_i64x2_shuffle(b.lo, b.hi, 0, 2)};
    odd  = {wasm_i64x2_shuffle(a.lo, a.hi, 1, 3), wasm_i64x2_shuffle(b.lo, b.hi, 1, 3)};
  }
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    const Vec a = r0, b = r1, c = r2, d = r3;
    r0 = {wasm_i64x2_shuffle(a.lo, b.lo, 0, 2), wasm_i64x2_shuffle(c.lo, d.lo, 0, 2)};
    r1 = {wasm_i64x2_shuffle(a.lo, b.lo, 1, 3), wasm_i64x2_shuffle(c.lo, d.lo, 1, 3)};
    r2 = {wasm_i64x2_shuffle(a.hi, b.hi, 0, 2), wasm_i64x2_shuffle(c.hi, d.hi, 0, 2)};
    r3 = {wasm_i64x2_shuffle(a.hi, b.hi, 1, 3), wasm_i64x2_shuffle(c.hi, d.hi, 1, 3)};
  }

  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return {b.lo, a.hi}; }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s)
  {
    return {wasm_f64x2_replace_lane(a.lo, 0, s), a.hi};
  }
  static ALWAYS_INLINE(Vec) reverse(Vec a)
  {
    return {wasm_i64x2_shuffle(a.hi, a.hi, 1, 0), wasm_i64x2_shuffle(a.lo, a.lo, 1, 0)};
  }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a) { return {a.hi, a.lo}; }
};
}  // namespace
#  define PF_OPS WasmF64x4
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_HALVES

#  define SIMD_SZ 4

#  define VARCH "WASM-SIMD"

#endif

#endif  // PF_WASM_F64_H
