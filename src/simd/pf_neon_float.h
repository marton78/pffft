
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

#ifndef PF_NEON_FLT_H
#define PF_NEON_FLT_H

/* NEON, float, 4 lanes: the operations as pf_ops.h describes them.
   The architecture alone does not imply NEON: it is optional on ARMv7 and can
   be disabled on AArch64 (+nosimd). The compiler defines __ARM_NEON when it may
   emit NEON; not the legacy __ARM_NEON__, which Apple clang keeps defining with
   +nosimd. The compiler defines __arm__ for 32-bit Arm only. */
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(__ARM_NEON)
#  include <arm_neon.h>
namespace {
struct NeonF32x4
{
  static constexpr int lanes = 4;

  using Scalar = float;
  using Reg    = float32x4_t;
  /* The alignment of Vec is also the one that the buffers must have
     (buffer_align):
     - 64-bit Arm: 4 bytes. The instructions ldr and str take any address, so
       the transforms accept every buffer of floats. The alignment of
       float32x4_t is 16 bytes. A compiler may rely on the alignment of a type,
       so a pointer to float32x4_t must not point into such a buffer.
     - 64-bit Arm with -mstrict-align: 16 bytes, the alignment of float32x4_t.
       The compiler may not use ldr and str on an address that can be aligned
       less than the register. For a type that is aligned to 4 bytes, it loads
       each vector in pieces, and the kernels get two to four times as long.
       Clang does not define __ARM_FEATURE_UNALIGNED then. GCC defines it
       always, so cmake/kernel_cxx.cmake undefines it.
     - 32-bit Arm: the alignment of float32x4_t, which is 8 bytes. With Clang
       for Android, it is 16 bytes. GCC and Clang load and store the vectors
       with vld1.64 and vst1.64 and a hint that the address has this alignment.
       These instructions fault on a buffer that is aligned less. */
#  if !defined(__arm__) && defined(__ARM_FEATURE_UNALIGNED)
  using Vec __attribute__((aligned(4))) = float32x4_t;
#  else
  using Vec = float32x4_t;
#  endif
  /* The union has the alignment of Vec. The attribute "packed" is there for
     clang-cl, which follows Microsoft's ABI. Without the attribute, this ABI
     gives the union the 16 bytes of float32x4_t. */
  union __attribute__((packed, aligned(alignof(Vec)))) PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };
  static constexpr int buffer_align = alignof(Vec);
  static constexpr int stack_align  = alignof(Reg);

  static ALWAYS_INLINE(Vec) zero() { return vdupq_n_f32(0); }
  /* a load that fills all lanes, so by reference: GCC for 32-bit Arm moves a
     value through a core register instead */
  static ALWAYS_INLINE(Vec) set1(const Scalar& s) { return vld1q_dup_f32(&s); }
  static ALWAYS_INLINE(Vec) add(Vec a, Vec b) { return vaddq_f32(a, b); }
  static ALWAYS_INLINE(Vec) sub(Vec a, Vec b) { return vsubq_f32(a, b); }
  static ALWAYS_INLINE(Vec) mul(Vec a, Vec b) { return vmulq_f32(a, b); }
/* the fused multiply-add where there is one: on 64-bit Arm always, on 32-bit
   Arm with VFPv4 */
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
  /* 32-bit Arm has no vector division or square root, only estimates of the
     reciprocal (vrecpeq_f32) and of the reciprocal square root (vrsqrteq_f32)
     of about 8 bits. Two Newton steps each give nearly float precision (one
     step, as sse2neon's _mm_div_ps, about 16 bits). sqrt needs a > 0: at 0
     the estimate is infinite and the result NaN. */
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

  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const float32x4x2_t t = vzipq_f32(a, b);
    lo                    = t.val[0];
    hi                    = t.val[1];
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    const float32x4x2_t t = vuzpq_f32(a, b);
    even                  = t.val[0];
    odd                   = t.val[1];
  }
#  ifdef __arm__
  /* inline asm (vtrn, vswp), which is faster than intrinsics */
  static ALWAYS_INLINE(void) transpose4(Vec& r0, Vec& r1, Vec& r2, Vec& r3)
  {
    __asm__("vtrn.32 %q0, %q1;\n vtrn.32 %q2,%q3\n vswp %f0,%e2\n vswp %f1,%e3"
            : "+w"(r0), "+w"(r1), "+w"(r2), "+w"(r3));
  }
#  else
  /* trn1/trn2 at 32-bit and 64-bit granularity.
     This avoids float32x4x2_t struct intermediates from vzipq, giving
     the compiler single-vector results and better register allocation.
     Step 1: trn1/trn2.4s transpose pairs of 32-bit elements.
     Step 2: trn1/trn2.2d (via f64 reinterpret) swap 64-bit halves. */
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
} /* namespace */
#  define PF_OPS NeonF32x4

/* The macros copy the inputs before the call and the outputs after it. If the
   functions write the outputs, Clang computes the addresses in another way, and
   either the loop of passb8_il or that of passb4_il gets 5% longer. */
#  define PF_NEON_SHUFFLE(function, a, b, out0, out1) \
    do {                                              \
      const typename Ops::Reg a_ = (a), b_ = (b);     \
      typename Ops::Reg       out0_, out1_;           \
      function(a_, b_, out0_, out1_);                 \
      out0 = out0_;                                   \
      out1 = out1_;                                   \
    } while (0)
#  define INTERLEAVE2(a, b, lo, hi)      PF_NEON_SHUFFLE(Ops::interleave2, a, b, lo, hi)
#  define UNINTERLEAVE2(a, b, even, odd) PF_NEON_SHUFFLE(Ops::uninterleave2, a, b, even, odd)

#  define SIMD_SZ 4

#  define VARCH "NEON"

#endif

#endif /* PF_NEON_FLT_H */

