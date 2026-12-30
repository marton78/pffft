// Copyright (c) 2026 Márton Danóczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for float with Helium: four lanes in one register of 128 bits, for small Arm
CPUs such as Cortex-M55 and Cortex-M85.

Helium is the vector extension of the architecture Armv8.1-M. Its official name is M-Profile Vector
Extension, MVE. It has no vectors of double, so there is no backend for double.

This backend is experimental. A build uses it only if `PFFFT_ENABLE_HELIUM` is defined. Its results
are tested in the emulator QEMU, but its speed was not measured on a real CPU. So it can be slower
than scalar code.

`pf_ops.h` describes the functions and members of the struct. Two things are special about Helium:

- The arithmetic uses intrinsics, which have the same names as those of NEON. The operators + - * of
  the compiler would be shorter, but GCC 10 makes scalar code of most of them.
- Helium has no instructions that interleave or transpose registers, or that exchange 64-bit halves.
  But it has loads and stores that interleave: VST2, VLD2 and VLD4. So `interleave2()`,
  `uninterleave2()` and `transpose4()` go through a small array on the stack. `swap_hl()` moves a
  half as a lane of 64-bit integers.
*/

#ifndef PF_HELIUM_F32_H
#define PF_HELIUM_F32_H

#include "../pffft_config.h"
#include "pf_may_alias.h"

#if defined(__ARM_FEATURE_MVE) && (__ARM_FEATURE_MVE & 2)
#  include <arm_mve.h>
namespace {
/// The operations for four floats in one register.
struct HeliumF32x4
{
  static constexpr int lanes = 4;

  using Scalar = float;
  using Vec    = float32x4_t;
  using Reg    = Vec;

  /// A vector and its lanes.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  // This is 8 bytes. The code of GCC (instructions such as vldrw and vstrw) also works with 4
  // bytes. But the transforms access the arrays through pointers to Vec, so the code of a compiler
  // may need the alignment of Vec.
  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = alignof(Vec);

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return vdupq_n_f32(0); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return vdupq_n_f32(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return vaddq_f32(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return vsubq_f32(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return vmulq_f32(a, b); }
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return vfmaq_f32(c, a, b); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return vfmsq_f32(c, a, b); }
  // Helium has no division and no square root for vectors, and no instructions that estimate them.
  // So the scalar instructions of the FPU compute one lane after the other.
  static ALWAYS_INLINE(Vec) div(Vec a, Vec b)
  {
    Union x, y;
    x.v = a;
    y.v = b;
    x.f[0] /= y.f[0];
    x.f[1] /= y.f[1];
    x.f[2] /= y.f[2];
    x.f[3] /= y.f[3];
    return x.v;
  }
  static ALWAYS_INLINE(Vec) sqrt(Vec a)
  {
    Union x;
    x.v    = a;
    x.f[0] = __builtin_sqrtf(x.f[0]);
    x.f[1] = __builtin_sqrtf(x.f[1]);
    x.f[2] = __builtin_sqrtf(x.f[2]);
    x.f[3] = __builtin_sqrtf(x.f[3]);
    return x.v;
  }

  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return vld1q_f32(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return vld1q_f32(p); }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { vst1q_f32(p, v); }

  // The inputs are references. With values, the loops that GCC makes of an uninterleave2() of two
  // loads are longer.
  static ALWAYS_INLINE(void) interleave2(const Vec& a, const Vec& b, Vec& lo, Vec& hi)
  {
    alignas(16) Scalar  t[8];
    const float32x4x2_t in = {{a, b}};
    vst2q_f32(t, in);
    lo = vld1q_f32(t);
    hi = vld1q_f32(t + 4);
  }
  static ALWAYS_INLINE(void) uninterleave2(const Vec& a, const Vec& b, Vec& even, Vec& odd)
  {
    alignas(16) Scalar t[8];
    vst1q_f32(t, a);
    vst1q_f32(t + 4, b);
    const float32x4x2_t out = vld2q_f32(t);
    even                    = out.val[0];
    odd                     = out.val[1];
  }
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    alignas(16) Scalar t[16];
    vst1q_f32(t, r0);
    vst1q_f32(t + 4, r1);
    vst1q_f32(t + 8, r2);
    vst1q_f32(t + 12, r3);
    const float32x4x4_t out = vld4q_f32(t);
    r0                      = out.val[0];
    r1                      = out.val[1];
    r2                      = out.val[2];
    r3                      = out.val[3];
  }

  // The function moves the lower half of b as one 64-bit integer. GCC sets lane 0 correctly in this
  // way, but not lane 1, see reverse_pairs().
  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b)
  {
    const uint64x2_t r = vsetq_lane_u64(vgetq_lane_u64(vreinterpretq_u64_f32(b), 0),
                                        vreinterpretq_u64_f32(a), 0);
    return vreinterpretq_f32_u64(r);
  }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s) { return vsetq_lane_f32(s, a, 0); }
  // The function moves the four lanes one by one, because GCC compiles the intrinsics for 64-bit
  // halves wrongly: vsetq_lane_u64 takes the wrong registers for lane 1 (GCC 10 to 14.1), and
  // vcreateq_u64 exchanges its arguments (GCC 10 to 12.2).
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a)
  {
    Vec r = vsetq_lane_f32(vgetq_lane_f32(a, 2), a, 0);
    r     = vsetq_lane_f32(vgetq_lane_f32(a, 3), r, 1);
    r     = vsetq_lane_f32(vgetq_lane_f32(a, 0), r, 2);
    return vsetq_lane_f32(vgetq_lane_f32(a, 1), r, 3);
  }
  static ALWAYS_INLINE(Vec) reverse(Vec a) { return reverse_pairs(vrev64q_f32(a)); }
};
}  // namespace
#  define PF_OPS HeliumF32x4

#  define SIMD_SZ 4

#  define VARCH "Helium"

#endif

#endif  // PF_HELIUM_F32_H
