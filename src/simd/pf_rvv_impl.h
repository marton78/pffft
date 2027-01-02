// Copyright (c) 2026 Michael Neuling
// SPDX-License-Identifier: NCL

/**
@file
@brief The body of the two SIMD backends for the vector instructions of RISC-V (RVV 1.0) with four
lanes: `pf_rvv_f32.h` and `pf_rvv_f64.h`.

`pf_ops.h` describes the functions and members of the struct. The comments here say only what is
special about RISC-V.

Each of the two headers includes this file once, after it has defined these macros for its
precision:

    PF_RVV_OPS      the name of the struct
    PF_RVV_SCALAR   the type of a lane: float or double
    PF_RVV_SQRT     the square root of a lane, a builtin function of GCC and Clang

If the macros are not defined, for example in an editor that shows this file alone, the file has the
code for float.

**The vectors.** The length of a vector register, VLEN, depends on the CPU: it is 128 bits or more.
But `Vec` always has four lanes. It is a vector type of the compiler, made with the attribute
`vector_size` of GCC. The compiler translates the operations into vector instructions, such as
vfadd.vv, vfmul.vv and vfmadd.vv.

The compiler also chooses how many registers and how many instructions an operation takes. This
depends on the smallest VLEN that the target of the compiler promises. The options `zvl256b` and
similar ones in `-march` say this length, and the macro `__riscv_v_min_vlen` contains it. An
instruction can work on several consecutive registers at once. These registers are a register group,
and their number is called LMUL. For example, four doubles are 256 bits. If the target promises only
128 bits, GCC 14 adds two such vectors with two instructions, and Clang 18 with one instruction on
register groups of two registers.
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
/// The operations for four scalars in one vector.
struct PF_RVV_OPS
{
  static constexpr int lanes = 4;

  using Scalar = PF_RVV_SCALAR;

  // The vector is aligned like one lane. The attribute must stand at this place: after the type,
  // Clang ignores the alignment.
  using Vec __attribute__((vector_size(4 * sizeof(Scalar)), aligned(alignof(Scalar)))) = Scalar;
  static_assert(alignof(Vec) == alignof(Scalar), "the vector type has another alignment");
  using Reg = Vec;

  /// A vector and its lanes.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  // The loads and stores accept any address that is aligned like one lane. But `buffer_align` is
  // the size of a whole vector. So the self-test (`--test-simd`) sees both aligned and unaligned
  // addresses, as with SSE and AVX.
  static constexpr int buffer_align = sizeof(Vec);
  static constexpr int stack_align  = alignof(Vec);
#if defined(__GNUC__) && !defined(__clang__)
  // The passes store no whole cache lines if a vector takes two registers. This is the case for
  // double if the target does not promise 256 bits. GCC 14 runs out of registers in these loops: on
  // the SpacemiT X60, real transforms took 20 to 55% more time. With GCC 15, they took 7 to 25%
  // more time in the cache. Clang 19 gains from whole lines, so it does not have this constant.
  static constexpr bool whole_lines = 8 * sizeof(Vec) <= __riscv_v_min_vlen;
#endif

  // If a vector takes more than one register, single scalars are faster than the shuffles of
  // `pffft_zreorder()` on the SpacemiT X60 (docs/tuning.md). In practice, this is double if the
  // target does not promise 256 bits.
  static constexpr bool zreorder_by_scalars = 8 * sizeof(Vec) > __riscv_v_min_vlen;

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return Vec{0, 0, 0, 0}; }
  // This is a list of four lanes, and not a shuffle of one lane. For double without `zvl256b`, GCC
  // 14 and 15 make longer code of the shuffle.
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return Vec{s, s, s, s}; }
  // The vector type has no operator for the square root, so the function computes one lane after
  // the other.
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

  // interleave2() computes both results before it writes the first one. If it writes each result
  // immediately, GCC 14 makes zreorder() longer, for double with `zvl256b`. For uninterleave2(),
  // the opposite is true: if it computes both results first, the loop of real_reorder_preprocess()
  // is longer with -O2.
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
  // This is a shuffle, and not a[0] = s. With the assignment, GCC 14 runs out of registers in
  // real_finalize(), for double without `zvl256b`. Then the compiler needs the vector length for
  // each address on the stack, and reads it each time.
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
}  // namespace
#  define PF_OPS PF_RVV_OPS

// The macros for arithmetic are the operators of Vec, in the expressions of pf_ops.h. Functions
// would give other results, because the compiler would then fuse other products with sums.
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_OPERATORS

/// Transposes the 4x4 matrix with the rows r0 to r3, in place. This is a macro and not the function
/// `transpose4()` of the struct. With a function, in any form, Clang 18 computes the rows in
/// another order, and the loop of real_reorder_preprocess() is longer for double. Clang 21 to 23
/// make equally good code of a function.
///
/// There are two ways, with eight shuffles each. The first step takes either the even and the odd
/// columns of two rows, or the left and the right half. Clang needs fewer instructions for the
/// first way, and GCC for the second one.
#  if defined(__clang__)
#    define VTRANSPOSE4(r0, r1, r2, r3)                                                          \
      do {                                                                                       \
        const typename Ops::Vec row_0   = (r0);                                                  \
        const typename Ops::Vec row_1   = (r1);                                                  \
        const typename Ops::Vec row_2   = (r2);                                                  \
        const typename Ops::Vec row_3   = (r3);                                                  \
        const typename Ops::Vec even_01 = __builtin_shufflevector(row_0, row_1, 0, 4, 2, 6);     \
        const typename Ops::Vec odd_01  = __builtin_shufflevector(row_0, row_1, 1, 5, 3, 7);     \
        const typename Ops::Vec even_23 = __builtin_shufflevector(row_2, row_3, 0, 4, 2, 6);     \
        const typename Ops::Vec odd_23  = __builtin_shufflevector(row_2, row_3, 1, 5, 3, 7);     \
        r0                              = __builtin_shufflevector(even_01, even_23, 0, 1, 4, 5); \
        r1                              = __builtin_shufflevector(odd_01, odd_23, 0, 1, 4, 5);   \
        r2                              = __builtin_shufflevector(even_01, even_23, 2, 3, 6, 7); \
        r3                              = __builtin_shufflevector(odd_01, odd_23, 2, 3, 6, 7);   \
      } while (0)
#  else
#    define VTRANSPOSE4(r0, r1, r2, r3)                                                    \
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
#  endif

#  define SIMD_SZ 4

#  define VARCH "RVV"

#endif

#endif  // PF_RVV_IMPL_H
