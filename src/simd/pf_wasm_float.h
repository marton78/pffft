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

#ifndef PF_WASM_FLT_H
#define PF_WASM_FLT_H

/* WebAssembly SIMD, float, 4 lanes: the operations as pf_ops.h describes them */
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(__wasm_simd128__)
#  include <wasm_simd128.h>
namespace {
struct WasmF32x4
{
  static constexpr int  lanes          = 4;
  static constexpr bool requires_align = false;

  using Scalar = float;
  using Reg    = v128_t;
  /* The alignment of Vec is the alignment that aligned() asks for: 4 bytes.
     The loads and stores of WebAssembly take any address, so the transforms
     accept every buffer of floats. The alignment of v128_t is 16 bytes. A
     compiler may rely on the alignment of a type, so a pointer to v128_t must
     not point into such a buffer. */
  using Vec __attribute__((aligned(4))) = v128_t;
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };
  static constexpr int stack_align = alignof(Reg);

  static ALWAYS_INLINE(Vec) zero() { return wasm_f32x4_splat(0); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return wasm_f32x4_splat(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return wasm_f32x4_add(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return wasm_f32x4_sub(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return wasm_f32x4_mul(a, b); }
/* Use relaxed FMA when available, otherwise emulate with mul+add/sub */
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
  static ALWAYS_INLINE(bool) aligned(const void* p) { return ((uintptr_t) p & 0x3) == 0; }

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

  /* not wasm_i32x4_shuffle, an intrinsic that Clang does not optimise: it
     then unrolls loops of zreorder, 813 instructions instead of 657 */
  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b) { return __builtin_shufflevector(b, a, 0, 1, 6, 7); }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s) { return wasm_f32x4_replace_lane(a, 0, s); }
  static ALWAYS_INLINE(Vec) reverse(Vec a) { return wasm_i32x4_shuffle(a, a, 3, 2, 1, 0); }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a) { return wasm_i64x2_shuffle(a, a, 1, 0); }
};
} /* namespace */
#  define PF_OPS WasmF32x4

#  define SIMD_SZ 4

#  define VARCH "WASM-SIMD"

#endif

#endif /* PF_WASM_FLT_H */
