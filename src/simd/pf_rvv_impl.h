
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

/*
  RISC-V Vector (RVV 1.0): four lanes of GCC's vector types (vector_size),
  which the compiler lowers to RVV instructions (vfadd.vv/vfmul.vv/
  vfmadd.vv/...), and the operations on them as pf_ops.h describes them.

  The body of pf_rvv_f32.h and pf_rvv_f64.h. Each includes it once, after
  these definitions for its precision:
    PF_RVV_OPS     the name of the struct
    PF_RVV_SCALAR  the type of a lane (float, double)
    PF_RVV_SQRT    the square root of a lane (a GCC/Clang builtin)
  Without them, as in an editor that shows this file alone, it has the code for float.
*/
#ifndef PF_RVV_IMPL_H
#define PF_RVV_IMPL_H

#ifndef PF_RVV_OPS
#  define PF_RVV_OPS    RvvF32x4
#  define PF_RVV_SCALAR float
#  define PF_RVV_SQRT   __builtin_sqrtf
#endif

#include "../pffft_config.h"
#include "pf_may_alias.h"
#include "pf_ops_settings.h"

#if defined(__riscv_vector)
namespace {
struct PF_RVV_OPS
{
  static constexpr int lanes = 4;

  using Scalar = PF_RVV_SCALAR;
  /* aligned like one lane. The attribute has to stand here: after the type,
     Clang ignores the alignment. */
  using Vec __attribute__((vector_size(4 * sizeof(Scalar)), aligned(alignof(Scalar)))) = Scalar;
  static_assert(alignof(Vec) == alignof(Scalar), "the vector type has another alignment");
  using Reg = Vec;

  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };
  /* A whole vector, though the loads and stores take any address that is
     aligned as one lane: so the self-test (--test-simd) sees a mix of aligned
     and unaligned addresses, as with SSE and AVX. */
  static constexpr int buffer_align = sizeof(Vec);
  static constexpr int stack_align  = alignof(Vec);
#if defined(__GNUC__) && !defined(__clang__)
  /* No whole-line stores where a vector takes two registers (double without
     zvl256b). GCC 14 runs out of registers in these loops: real transforms
     took 20 to 55% more time on a SpacemiT X60, and 7 to 25% more in the
     cache with GCC 15. Clang 19 gains from them. */
  static constexpr bool whole_lines = 8 * sizeof(Vec) <= __riscv_v_min_vlen;
#endif
  /* Where a vector takes more than one register, single scalars are faster on
     the X60 than the shuffles of zreorder (docs/tuning.md). In practice, this
     is double without zvl256b. */
  static constexpr bool zreorder_by_scalars = 8 * sizeof(Vec) > __riscv_v_min_vlen;

  static ALWAYS_INLINE(Vec) zero() { return Vec{0, 0, 0, 0}; }
  /* A literal, not a shuffle of one lane: without zvl256b, GCC 14 and 15 make
     longer code of the shuffle for double. */
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return Vec{s, s, s, s}; }
  /* no operator for the square root: lane by lane */
  static ALWAYS_INLINE(Vec) sqrt(Vec a)
  {
    a[0] = PF_RVV_SQRT(a[0]);
    a[1] = PF_RVV_SQRT(a[1]);
    a[2] = PF_RVV_SQRT(a[2]);
    a[3] = PF_RVV_SQRT(a[3]);
    return a;
  }

  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return *reinterpret_cast<const Vec*>(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return *reinterpret_cast<const Vec*>(p); }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { *reinterpret_cast<Vec*>(p) = v; }

  /* both results before the first output: with each written right away,
     GCC 14 makes zreorder longer for double with zvl256b. In uninterleave2
     it is the other way round: with both results first, the loop of
     real_reorder_preprocess gets longer at -O2. */
  static ALWAYS_INLINE(void) interleave2(Vec a, Vec b, Vec& lo, Vec& hi)
  {
    const Vec l = __builtin_shufflevector(a, b, 0, 4, 1, 5);
    const Vec h = __builtin_shufflevector(a, b, 2, 6, 3, 7);
    lo          = l;
    hi          = h;
  }
  static ALWAYS_INLINE(void) uninterleave2(Vec a, Vec b, Vec& even, Vec& odd)
  {
    even = __builtin_shufflevector(a, b, 0, 2, 4, 6);
    odd  = __builtin_shufflevector(a, b, 1, 3, 5, 7);
  }

  static ALWAYS_INLINE(Vec) swap_hl(Vec a, Vec b)
  {
    return __builtin_shufflevector(b, a, 0, 1, 6, 7);
  }
  /* A shuffle, not a[0] = s: without zvl256b, GCC 14 runs out of registers
     with the assignment in real_finalize for double, and then every address on
     its stack needs a read of the vector length. */
  static ALWAYS_INLINE(Vec) set_lane0(Vec a, Scalar s)
  {
    return __builtin_shufflevector(a, set1(s), 4, 1, 2, 3);
  }
  static ALWAYS_INLINE(Vec) reverse(Vec a) { return __builtin_shufflevector(a, a, 3, 2, 1, 0); }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec a)
  {
    return __builtin_shufflevector(a, a, 2, 3, 0, 1);
  }
};
} /* namespace */
#  define PF_OPS PF_RVV_OPS

/* The arithmetic is the operators of Vec, in the expressions that pf_ops.h
   writes: functions would fuse other products and change the results. */
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_OPERATORS

/* A macro, not a function of the struct: with a function, in any form,
   Clang 18 computes the rows in another order, which makes the loop of
   real_reorder_preprocess longer for double. Clang 21 to 23 do as well with a
   function. */
#  define VTRANSPOSE4(r0, r1, r2, r3)                                                    \
    do {                                                                                 \
      const typename Ops::Vec row_0 = (r0);                                              \
      const typename Ops::Vec row_1 = (r1);                                              \
      const typename Ops::Vec row_2 = (r2);                                              \
      const typename Ops::Vec row_3 = (r3);                                              \
      const typename Ops::Vec lo_01 = __builtin_shufflevector(row_0, row_1, 0, 4, 1, 5); \
      const typename Ops::Vec hi_01 = __builtin_shufflevector(row_0, row_1, 2, 6, 3, 7); \
      const typename Ops::Vec lo_23 = __builtin_shufflevector(row_2, row_3, 0, 4, 1, 5); \
      const typename Ops::Vec hi_23 = __builtin_shufflevector(row_2, row_3, 2, 6, 3, 7); \
      r0                            = __builtin_shufflevector(lo_01, lo_23, 0, 1, 4, 5); \
      r1                            = __builtin_shufflevector(lo_01, lo_23, 2, 3, 6, 7); \
      r2                            = __builtin_shufflevector(hi_01, hi_23, 0, 1, 4, 5); \
      r3                            = __builtin_shufflevector(hi_01, hi_23, 2, 3, 6, 7); \
    } while (0)

#  define SIMD_SZ 4

#  define VARCH "RVV"

#endif

#endif /* PF_RVV_IMPL_H */
