/* Copyright (c) 2026  Márton Danóczy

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

#ifndef PF_HELIUM_F32_H
#define PF_HELIUM_F32_H

/*
  Arm Helium (M-Profile Vector Extension, MVE), float, 4 lanes, for Armv8.1-M
  cores such as Cortex-M55 and Cortex-M85: the operations as pf_ops.h
  describes them.

  Experimental and opt-in via PFFFT_ENABLE_HELIUM: it is verified for
  correctness under QEMU, but not benchmarked on hardware, so it may be
  slower than the scalar code it replaces.

  The arithmetic maps 1:1 to NEON-style intrinsics; not to the compiler's
  vector operators, most of which GCC 10 turns into scalar code. MVE has no zip,
  unzip, transpose or 64-bit half operations, though; the shuffles go through
  a small stack buffer using the interleaving loads/stores VST2/VLD2/VLD4, or
  move 64-bit halves as integer lanes. MVE has no double precision lanes,
  so this is float only.
*/
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(PFFFT_ENABLE_HELIUM) && defined(__ARM_FEATURE_MVE) && (__ARM_FEATURE_MVE & 2)
#  include <arm_mve.h>
namespace {
struct HeliumF32x4
{
  static constexpr int lanes = 4;

  using Scalar = float;
  using Vec    = float32x4_t;
  using Reg    = Vec;
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };
  /* 8 bytes. GCC's code (vldrw, vstrw and the like) takes 4 bytes too, but
     nothing says that a compiler's code must: the buffers are accessed
     through pointers to Vec. */
  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = alignof(Vec);

  static ALWAYS_INLINE(Vec) zero() { return vdupq_n_f32(0); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return vdupq_n_f32(s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return vaddq_f32(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return vsubq_f32(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return vmulq_f32(a, b); }
  static ALWAYS_INLINE(Vec) madd(Vec a, Vec b, Vec c) { return vfmaq_f32(c, a, b); }
  static ALWAYS_INLINE(Vec) nmadd(Vec a, Vec b, Vec c) { return vfmsq_f32(c, a, b); }
  /* MVE has no vector division or square root, nor estimates of them: lane by
     lane with the FPU's scalar instructions */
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

  /* The inputs by reference: by value, GCC's loops with an uninterleave2 of two
     loads are longer. */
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

  /* This function moves a 64-bit half as an integer lane. GCC sets lane 0
     correctly, but not lane 1: see reverse_pairs(). */
  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b)
  {
    const uint64x2_t r = vsetq_lane_u64(vgetq_lane_u64(vreinterpretq_u64_f32(b), 0),
                                        vreinterpretq_u64_f32(a), 0);
    return vreinterpretq_f32_u64(r);
  }
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s) { return vsetq_lane_f32(s, a, 0); }
  /* This function moves the four lanes one by one, because GCC compiles the
     intrinsics for the halves wrongly: vsetq_lane_u64 takes the wrong
     registers for lane 1 (GCC 10 to 14.1), and vcreateq_u64 exchanges its
     arguments (GCC 10 to 12.2). */
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a)
  {
    Vec r = vsetq_lane_f32(vgetq_lane_f32(a, 2), a, 0);
    r     = vsetq_lane_f32(vgetq_lane_f32(a, 3), r, 1);
    r     = vsetq_lane_f32(vgetq_lane_f32(a, 0), r, 2);
    return vsetq_lane_f32(vgetq_lane_f32(a, 1), r, 3);
  }
  static ALWAYS_INLINE(Vec) reverse(Vec a) { return reverse_pairs(vrev64q_f32(a)); }
};
} /* namespace */
#  define PF_OPS HeliumF32x4

#  define SIMD_SZ 4

#  define VARCH "Helium"

#endif

#endif /* PF_HELIUM_F32_H */
