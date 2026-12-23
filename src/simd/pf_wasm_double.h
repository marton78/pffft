/*
   Copyright (c) 2026  Marton Danoczy ( marton78@gmail.com )
*/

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

#ifndef PF_WASM_DBL_H
#define PF_WASM_DBL_H

/* WebAssembly SIMD, double, 4 lanes in two vectors of 128 bits: the
   operations as pf_ops.h describes them */
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(__wasm_simd128__)
#  include "pf_may_alias.h"
#  include <wasm_simd128.h>
namespace {
struct WasmF64x4
{
  using Scalar = double;
  struct PF_MAY_ALIAS Vec
  {
    v128_t lo, hi;
  };

  /* the arithmetic of one half: see PF_ARITHMETIC_HALVES */
  static ALWAYS_INLINE(v128_t) half_set1(Scalar s) { return wasm_f64x2_splat(s); }
  static ALWAYS_INLINE(v128_t) half_add(v128_t a, v128_t b) { return wasm_f64x2_add(a, b); }
  static ALWAYS_INLINE(v128_t) half_sub(v128_t a, v128_t b) { return wasm_f64x2_sub(a, b); }
  static ALWAYS_INLINE(v128_t) half_mul(v128_t a, v128_t b) { return wasm_f64x2_mul(a, b); }
/* Use relaxed FMA when available, otherwise emulate with mul+add/sub */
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
  static ALWAYS_INLINE(bool) aligned(const void* p) { return ((uintptr_t) p & 0xF) == 0; }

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
} /* namespace */
#  define PF_OPS WasmF64x4
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_HALVES
using v4sf = WasmF64x4::Vec;

#  define SIMD_SZ 4

/* in the unnamed namespace in every file, not only where PF_LOCAL_TYPES_BEGIN
   opens it: the type of v is in one */
namespace {
typedef union PF_MAY_ALIAS v4sf_union {
  v4sf   v;
  double f[SIMD_SZ];
} v4sf_union;
} /* namespace */

#  define VARCH "WASM-SIMD"
#  define VREQUIRES_ALIGN 0

#endif

#endif /* PF_WASM_DBL_H */
