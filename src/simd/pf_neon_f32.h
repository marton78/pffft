// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for float with NEON: four lanes in one register of 128 bits, for 32-bit and
for 64-bit Arm.

`pf_ops.h` describes the functions and members of the struct. The comments here say only what is
special about NEON.

**When this file has code.** Not every Arm CPU has NEON: it is optional on ARMv7, and a flag can
disable it on 64-bit Arm (`+nosimd`). The compiler defines `__ARM_NEON` if it may use NEON. There is
an older macro `__ARM_NEON__`, but Apple Clang defines it even with `+nosimd`. The macro `__arm__`
means 32-bit Arm only.

**The alignment of the vectors.** The alignment of `Vec` is also the alignment that the arrays of a
transform must have (`buffer_align`). It depends on the target:

- 64-bit Arm: 4 bytes. The instructions ldr and str accept any address, so the transforms accept
  every array of floats. But the type `float32x4_t` of the compiler is aligned to 16 bytes, and a
  compiler may rely on the alignment of a type. So a pointer to `float32x4_t` must not point into
  such an array.
- 64-bit Arm with `-mstrict-align`: 16 bytes, the alignment of `float32x4_t`. With this option, the
  compiler may not use ldr and str if the address can be aligned less than the register. For a type
  that is aligned to 4 bytes, it would load each vector in pieces, and the kernels would be two to
  four times as long. In this case, Clang does not define `__ARM_FEATURE_UNALIGNED`. GCC always
  defines this macro, so `cmake/kernel_cxx.cmake` undefines it.
- 32-bit Arm: the alignment of `float32x4_t`, which is 8 bytes, or 16 bytes with Clang for Android.
  GCC and Clang load and store the vectors with vld1.64 and vst1.64, and promise the CPU that the
  address has this alignment. If an array is aligned less, these instructions fault.
*/

#ifndef PF_NEON_F32_H
#define PF_NEON_F32_H

#include "../pffft_config.h"
#include "pf_may_alias.h"

#if defined(__ARM_NEON)
#  include <arm_neon.h>
namespace {
/// The operations for four floats in one register.
struct NeonF32x4
{
  static constexpr int lanes = 4;

  using Scalar = float;
  using Reg    = float32x4_t;
#  if !defined(__arm__) && defined(__ARM_FEATURE_UNALIGNED)
  using Vec __attribute__((aligned(4))) = float32x4_t;
#  else
  using Vec = float32x4_t;
#  endif

  /// A vector and its lanes. The union has the alignment of `Vec`. The attribute "packed" is there
  /// for clang-cl, which follows the ABI of Microsoft. Without the attribute, this ABI aligns the
  /// union to 16 bytes, like `float32x4_t`.
  union __attribute__((packed, aligned(alignof(Vec)))) PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = alignof(Reg);

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return vdupq_n_f32(0); }
  // The instruction loads the scalar into all lanes, so the parameter is a reference. With a value,
  // GCC for 32-bit Arm would move the scalar through a core register.
  static ALWAYS_INLINE(Vec) set1(const Scalar& s) { return vld1q_dup_f32(&s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return vaddq_f32(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return vsubq_f32(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return vmulq_f32(a, b); }
// FMA rounds once. All 64-bit Arm CPUs have it, and 32-bit ones with VFPv4. The other functions
// round the product and the sum.
#  if !defined(__arm__) || defined(__ARM_FEATURE_FMA)
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return vfmaq_f32(c, a, b); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return vfmsq_f32(c, a, b); }
#  else
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return vmlaq_f32(c, a, b); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return vmlsq_f32(c, a, b); }
#  endif

#  ifndef __arm__
  static ALWAYS_INLINE(Vec) div(Vec a, Vec b) { return vdivq_f32(a, b); }
  static ALWAYS_INLINE(Vec) sqrt(Vec a) { return vsqrtq_f32(a); }
#  else
  // 32-bit Arm has no division and no square root for vectors. It has only instructions that
  // estimate 1/b (vrecpeq_f32) and 1/sqrt(a) (vrsqrteq_f32) to about 8 bits. Each Newton step
  // doubles the number of correct bits. One step, as in `_mm_div_ps` of sse2neon, gives about 16
  // bits. Two steps give nearly the precision of float.
  //
  // sqrt() needs a > 0: for 0, the estimate is infinite and the result is NaN.
  static ALWAYS_INLINE(Vec) div(Vec a, Vec b)
  {
    Vec r = vrecpeq_f32(b);
    r     = vmulq_f32(r, vrecpsq_f32(b, r));
    r     = vmulq_f32(r, vrecpsq_f32(b, r));
    return vmulq_f32(a, r);
  }
  static ALWAYS_INLINE(Vec) sqrt(Vec a)
  {
    Vec e = vrsqrteq_f32(a);
    e     = vmulq_f32(e, vrsqrtsq_f32(vmulq_f32(a, e), e));
    e     = vmulq_f32(e, vrsqrtsq_f32(vmulq_f32(a, e), e));
    return vmulq_f32(a, e);
  }
#  endif

  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return vld1q_f32(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return vld1q_f32(p); }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { vst1q_f32(p, v); }

  // Here and in uninterleave2(), the function writes its second result first. In the other order,
  // the loops that Clang makes of passb8_interleaved() and passb6_interleaved() are longer
  // (docs/tuning.md).
  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const float32x4x2_t t = vzipq_f32(a, b);
    hi                    = t.val[1];
    lo                    = t.val[0];
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    const float32x4x2_t t = vuzpq_f32(a, b);
    odd                   = t.val[1];
    even                  = t.val[0];
  }
#  ifdef __arm__
  // inline assembly (vtrn, vswp), because it is faster than the intrinsics
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    __asm__("vtrn.32 %q0, %q1;\n vtrn.32 %q2,%q3\n vswp %f0,%e2\n vswp %f1,%e3"
            : "+w"(r0), "+w"(r1), "+w"(r2), "+w"(r3));
  }
#  else
  // Two steps, both with the instructions trn1 and trn2:
  // 1. on lanes of 32 bits: transposes the 2x2 matrices in each pair of rows
  // 2. on lanes of 64 bits, with a cast to double: exchanges the halves of the rows
  //
  // The intrinsic vzipq would return a struct of two vectors (float32x4x2_t). With single vectors
  // as results, the compiler makes better use of the registers.
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    const float64x2_t t0 = vreinterpretq_f64_f32(vtrn1q_f32(r0, r1));
    const float64x2_t t1 = vreinterpretq_f64_f32(vtrn2q_f32(r0, r1));
    const float64x2_t t2 = vreinterpretq_f64_f32(vtrn1q_f32(r2, r3));
    const float64x2_t t3 = vreinterpretq_f64_f32(vtrn2q_f32(r2, r3));
    r0                   = vreinterpretq_f32_f64(vtrn1q_f64(t0, t2));
    r2                   = vreinterpretq_f32_f64(vtrn2q_f64(t0, t2));
    r1                   = vreinterpretq_f32_f64(vtrn1q_f64(t1, t3));
    r3                   = vreinterpretq_f32_f64(vtrn2q_f64(t1, t3));
  }
#  endif

  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b)
  {
    return vcombine_f32(vget_low_f32(b), vget_high_f32(a));
  }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s) { return vsetq_lane_f32(s, a, 0); }
  static ALWAYS_INLINE(Vec) reverse(Vec a)
  {
    return vcombine_f32(vrev64_f32(vget_high_f32(a)), vrev64_f32(vget_low_f32(a)));
  }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a) { return vextq_f32(a, a, 2); }
};
}  // namespace
#  define PF_OPS NeonF32x4

#  define SIMD_SZ 4

#  define VARCH "NEON"

#endif

#endif  // PF_NEON_F32_H

