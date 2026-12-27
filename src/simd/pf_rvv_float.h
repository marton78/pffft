
/* Copyright (c) 2026  Michael Neuling ( mikey@neuling.org )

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

#ifndef PF_RVV_FLT_H
#define PF_RVV_FLT_H

/*
  RISC-V Vector (RVV 1.0), single precision (pf_rvv_impl.h).

  The backend has four lanes: vectors of 128 bits with a fixed length, made
  with GCC's vector_size attribute. The compiler translates the operations into
  RVV instructions (vfadd.vv, vfmul.vv, vfmadd.vv, ...). The compiler also chooses
  how many registers form a group (LMUL) and how many instructions an operation
  takes, by the smallest VLEN that its target promises.
*/
#if defined(__riscv_vector)
#  define PF_RVV_OPS    RvvF32x4
#  define PF_RVV_SCALAR float
#  define PF_RVV_SQRT   __builtin_sqrtf
#  include "pf_rvv_impl.h"
#endif

/*
  Single precision with eight lanes: the struct PF_OPS_EIGHT, next to the struct with four lanes
  (PF_OPS). new_setup() in src/fft/api.hpp decides which transforms run with it. The struct is in
  64-bit code only, and only if the compiler knows that a register has at least 256 bits.
  PFFFT_DISABLE_WIDE leaves the struct out.

  Shuffles between registers are slow on RISC-V, and an 8x8 transpose needs 24 of them. A strided
  segment load transposes while it loads, and takes less time than the shuffles (docs/tuning.md). So
  the functions that move whole blocks between registers and memory use the segment instructions.
*/
#if defined(__riscv_vector) && __riscv_xlen == 64 && __riscv_v_min_vlen >= 256 && \
    !defined(PFFFT_SIMD_DISABLE) && !defined(PFFFT_DISABLE_WIDE) &&               \
    ((defined(__clang__) && __clang_major__ >= 17) || (!defined(__clang__) && __GNUC__ >= 14))
#  include <stddef.h> /* ptrdiff_t */
#  if defined(__clang__)
#    include <riscv_vector.h>
#  endif
namespace {
struct RvvF32x8
{
  static constexpr int lanes = 8;

  using Scalar = float;
  /* the attribute as in pf_rvv_impl.h */
  using Vec __attribute__((vector_size(8 * sizeof(Scalar)), aligned(alignof(Scalar)))) = Scalar;
  static_assert(alignof(Vec) == alignof(Scalar), "the vector type has another alignment");
  using Reg = Vec;
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };
  /* The transforms take float buffers that are aligned to 16 bytes. On the X60, such loads and stores
     cost nothing extra, also across two cache lines. */
  static constexpr int buffer_align = 16;
  static constexpr int stack_align  = 16;

  static constexpr bool interleaved_access = true; /* store_interleaved, load_interleaved */

  static ALWAYS_INLINE(Vec) zero() { return set1(0); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return Vec{s, s, s, s, s, s, s, s}; }
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return *(const Vec*) p; }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return *(const Vec*) p; }

  static ALWAYS_INLINE(void) load_transpose8(const Vec* v, int st, Vec& r0, Vec& r1, Vec& r2,
                                             Vec& r3, Vec& r4, Vec& r5, Vec& r6, Vec& r7)
  {
    const Scalar*   p      = (const Scalar*) v;
    const ptrdiff_t stride = st * (ptrdiff_t) sizeof(Vec);
    load_columns(p, stride, r0, r1, r2, r3);
    load_columns(p + 4, stride, r4, r5, r6, r7);
  }
  static ALWAYS_INLINE(void) store_transpose8(Vec* v, int st, Vec r0, Vec r1, Vec r2, Vec r3,
                                              Vec r4, Vec r5, Vec r6, Vec r7, bool = false)
  {
    Scalar*         p      = (Scalar*) v;
    const ptrdiff_t stride = st * (ptrdiff_t) sizeof(Vec);
    store_columns(p, stride, r0, r1, r2, r3);
    store_columns(p + 4, stride, r4, r5, r6, r7);
  }

  /* The functions with segment instructions. load_columns loads four columns of a matrix with eight
     rows. Row k is at p + k * stride (stride in bytes). store_columns is the inverse. */
#  if defined(__clang__)
  /* Clang makes the segment instructions of these shuffles. */
  using Pair __attribute__((vector_size(16 * sizeof(Scalar)), aligned(alignof(Scalar)))) = Scalar;

  static ALWAYS_INLINE(void) store_interleaved(Vec* p, Vec a, Vec b)
  {
    *(Pair*) p =
        __builtin_shufflevector(a, b, 0, 8, 1, 9, 2, 10, 3, 11, 4, 12, 5, 13, 6, 14, 7, 15);
  }
  static ALWAYS_INLINE(void) load_interleaved(const Vec* p, Vec& even, Vec& odd)
  {
    const Pair x = *(const Pair*) p;
    even         = __builtin_shufflevector(x, x, 0, 2, 4, 6, 8, 10, 12, 14);
    odd          = __builtin_shufflevector(x, x, 1, 3, 5, 7, 9, 11, 13, 15);
  }

private:
  /* The strided instructions need the intrinsics. Clang converts between Vec and the type of the
     intrinsics only through memory. This is still faster than shuffles. */
  static ALWAYS_INLINE(Vec) to_vec(vfloat32m1_t x)
  {
    Vec v;
    __riscv_vse32_v_f32m1((Scalar*) &v, x, lanes);
    return v;
  }
  static ALWAYS_INLINE(vfloat32m1_t) from_vec(Vec v)
  {
    return __riscv_vle32_v_f32m1((const Scalar*) &v, lanes);
  }
  static ALWAYS_INLINE(void) load_columns(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                          Vec& c2, Vec& c3)
  {
    const vfloat32m1x4_t c = __riscv_vlsseg4e32_v_f32m1x4(p, stride, lanes);
    c0                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 0));
    c1                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 1));
    c2                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 2));
    c3                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 3));
  }
  static ALWAYS_INLINE(void) store_columns(Scalar* p, ptrdiff_t stride, Vec c0, Vec c1, Vec c2,
                                           Vec c3)
  {
    const vfloat32m1x4_t c =
        __riscv_vcreate_v_f32m1x4(from_vec(c0), from_vec(c1), from_vec(c2), from_vec(c3));
    __riscv_vssseg4e32_v_f32m1x4(p, stride, c, lanes);
  }
#  else
  /* GCC makes vrgather of the shuffles. With the intrinsics, GCC 14 keeps the groups of registers on
     its stack. So these are asm statements. A segment instruction needs consecutive registers: the
     variables name them. */
#    define PF_RVV_ASM(instruction) "vsetivli zero, 8, e32, m1, ta, ma\n\t" instruction

  static ALWAYS_INLINE(void) store_interleaved(Vec* p, Vec a, Vec b)
  {
    register Vec v8 __asm__("v8") = a;
    register Vec v9 __asm__("v9") = b;
    __asm__(PF_RVV_ASM("vsseg2e32.v v8, (%1)")
            : "=m"(*(Vec(*)[2]) p)
            : "r"(p), "vr"(v8), "vr"(v9)
            : "vl", "vtype");
  }
  static ALWAYS_INLINE(void) load_interleaved(const Vec* p, Vec& even, Vec& odd)
  {
    register Vec v8 __asm__("v8");
    register Vec v9 __asm__("v9");
    __asm__(PF_RVV_ASM("vlseg2e32.v v8, (%2)")
            : "=vr"(v8), "=vr"(v9)
            : "r"(p), "m"(*(const Vec(*)[2]) p)
            : "vl", "vtype");
    even = v8;
    odd  = v9;
  }

private:
  static ALWAYS_INLINE(void) load_columns(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                          Vec& c2, Vec& c3)
  {
    register Vec v8 __asm__("v8");
    register Vec v9 __asm__("v9");
    register Vec v10 __asm__("v10");
    register Vec v11 __asm__("v11");
    __asm__(PF_RVV_ASM("vlsseg4e32.v v8, (%4), %5")
            : "=vr"(v8), "=vr"(v9), "=vr"(v10), "=vr"(v11)
            : "r"(p), "r"(stride), "m"(*(const Scalar(*)[]) p)
            : "vl", "vtype");
    c0 = v8;
    c1 = v9;
    c2 = v10;
    c3 = v11;
  }
  static ALWAYS_INLINE(void) store_columns(Scalar* p, ptrdiff_t stride, Vec c0, Vec c1, Vec c2,
                                           Vec c3)
  {
    register Vec v8 __asm__("v8")   = c0;
    register Vec v9 __asm__("v9")   = c1;
    register Vec v10 __asm__("v10") = c2;
    register Vec v11 __asm__("v11") = c3;
    /* The clobber of all memory, instead of an output, keeps the blocks of a loop apart. GCC would
       mix the instructions of two blocks and need more register moves. */
    __asm__(PF_RVV_ASM("vssseg4e32.v v8, (%0), %1")
            :
            : "r"(p), "r"(stride), "vr"(v8), "vr"(v9), "vr"(v10), "vr"(v11)
            : "vl", "vtype", "memory");
  }
#    undef PF_RVV_ASM
#  endif
};
} /* namespace */
#  define PF_OPS_EIGHT RvvF32x8
#endif

#endif /* PF_RVV_FLT_H */
