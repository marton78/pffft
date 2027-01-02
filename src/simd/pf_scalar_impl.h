// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// SPDX-License-Identifier: NCL

/**
@file
@brief The scalar backends: code without vector instructions, for targets without a SIMD backend and
for builds with `PFFFT_SIMD_DISABLE`.

`pf_ops.h` describes the functions and members of the structs. The comments here say only what is
special about scalar code.

This file is the body of `pf_scalar_f32.h` and `pf_scalar_f64.h`. Each of them includes this file
once, after it has defined these macros for its precision:

    PF_SCALAR_TYPE    the type of a lane: float or double
    PF_SCALAR_ZERO    the number 0 as a literal of this type
    PF_SCALAR_SQRT    the square root function of this type, from math.h
    PF_SCALAR_OPS     the name of the struct with four lanes
    PF_SCALAR_OPS_1   the name of the struct with one lane

If the macros are not defined, for example in an editor that shows this file alone, the file has the
code for float.

There are two backends. If `PFFFT_SCALVEC_ENABLED` is defined, a vector has four lanes, in a struct
of four scalars. Otherwise, a vector is one scalar.
*/

#ifndef PF_SCALAR_IMPL_H
#define PF_SCALAR_IMPL_H

#ifndef PF_SCALAR_TYPE
#  define PF_SCALAR_TYPE  float
#  define PF_SCALAR_ZERO  0.f
#  define PF_SCALAR_SQRT  sqrtf
#  define PF_SCALAR_OPS   ScalarF32x4
#  define PF_SCALAR_OPS_1 ScalarF32x1
#endif

#include "../pffft_config.h"
// for the structs and unions below. The vector with one lane needs no PF_MAY_ALIAS: it is the
// scalar type itself, which can access the scalars of any object already.
#include "pf_may_alias.h"
#include "pf_ops_settings.h"

#include <math.h>

#ifdef PFFFT_SCALVEC_ENABLED
namespace {
/// The operations for four lanes in a struct of four scalars.
///
/// Only in `madd()` and `nmadd()`, the product and the sum of a lane are in the same expression. So
/// if the compiler fuses only within an expression, it fuses only there.
struct PF_SCALAR_OPS
{
  static constexpr int lanes = 4;

  using Scalar = PF_SCALAR_TYPE;

  /// The four lanes. `a` is lane 0.
  struct PF_MAY_ALIAS Vec
  {
    Scalar a, b, c, d;
  };
  using Reg = Vec;

#  if PFFFT_CLANG_RISCV_SCALAR
  // The calling convention of 64-bit RISC-V puts a struct of four floats into two integer
  // registers. Clang keeps these conversions in the code even where it inlines a function. So the
  // functions take references, and return a struct with a copy constructor of its own. The calling
  // convention passes such a struct in memory, and Clang removes this memory when it inlines.

  /// How the functions take a vector.
  using Arg = const Vec&;

  /// What the functions return.
  struct Result : Vec
  {
    /// Makes a vector of four scalars.
    /// @param a, b, c, d  the lanes 0 to 3
    ALWAYS_INLINE() Result(Scalar a, Scalar b, Scalar c, Scalar d) : Vec{a, b, c, d} {}

    /// Copies a vector.
    /// @param r  the vector
    ALWAYS_INLINE() Result(const Result& r) : Vec{r.a, r.b, r.c, r.d} {}

    Result(Result&&)                 = default;
    Result& operator=(const Result&) = default;
    Result& operator=(Result&&)      = default;
    ~Result()                        = default;
  };
#  else
  using Arg    = Vec;  ///< How the functions take a vector.
  using Result = Vec;  ///< What the functions return.
#  endif

  /// A vector and its lanes.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  // This is the size of a whole vector, as with SSE and AVX. The loads need only the alignment of
  // one scalar.
  static constexpr int buffer_align = sizeof(Vec);
  static constexpr int stack_align  = alignof(Vec);
#if defined(__riscv)
  // The passes store no whole cache lines (docs/tuning.md). On the SpacemiT X60, float took up to
  // 45% more time with them, and double up to 15%.
  static constexpr bool whole_lines = false;
#endif

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Result) zero() { return {0, 0, 0, 0}; }

  static ALWAYS_INLINE(Result) set1(Scalar s) { return {s, s, s, s}; }

  static ALWAYS_INLINE(Result) add(Arg x, Arg y)
  {
    return {x.a + y.a, x.b + y.b, x.c + y.c, x.d + y.d};
  }

  static ALWAYS_INLINE(Result) sub(Arg x, Arg y)
  {
    return {x.a - y.a, x.b - y.b, x.c - y.c, x.d - y.d};
  }

  static ALWAYS_INLINE(Result) mul(Arg x, Arg y)
  {
    return {x.a * y.a, x.b * y.b, x.c * y.c, x.d * y.d};
  }

  static ALWAYS_INLINE(Result) madd(Arg x, Arg y, Arg z)
  {
    return {x.a * y.a + z.a, x.b * y.b + z.b, x.c * y.c + z.c, x.d * y.d + z.d};
  }

  static ALWAYS_INLINE(Result) nmadd(Arg x, Arg y, Arg z)
  {
    return {z.a - x.a * y.a, z.b - x.b * y.b, z.c - x.c * y.c, z.d - x.d * y.d};
  }

  static ALWAYS_INLINE(Result) div(Arg x, Arg y)
  {
    return {x.a / y.a, x.b / y.b, x.c / y.c, x.d / y.d};
  }

  static ALWAYS_INLINE(Result) sqrt(Arg x)
  {
    return {::PF_SCALAR_SQRT(x.a), ::PF_SCALAR_SQRT(x.b), ::PF_SCALAR_SQRT(x.c),
            ::PF_SCALAR_SQRT(x.d)};
  }

  static ALWAYS_INLINE(Result) load(const Scalar* p) { return {p[0], p[1], p[2], p[3]}; }

  static ALWAYS_INLINE(Result) loadu(const Scalar* p) { return load(p); }

  static ALWAYS_INLINE(void) storeu(Scalar* p, Arg v)
  {
    p[0] = v.a;
    p[1] = v.b;
    p[2] = v.c;
    p[3] = v.d;
  }

  static ALWAYS_INLINE(Result) swap_hl(Arg x, Arg y) { return {y.a, y.b, x.c, x.d}; }

  static ALWAYS_INLINE(Result) set_lane0(Arg x, Scalar s) { return {s, x.b, x.c, x.d}; }

  static ALWAYS_INLINE(Result) reverse(Arg x) { return {x.d, x.c, x.b, x.a}; }

  static ALWAYS_INLINE(Result) reverse_pairs(Arg x) { return {x.c, x.d, x.a, x.b}; }
};
}  // namespace
#  define PF_OPS PF_SCALAR_OPS

// INTERLEAVE2, UNINTERLEAVE2 and VTRANSPOSE4 are macros here, and not functions of the struct. A
// macro reads each lane at the place where the argument is, which is often in memory. It reads the
// lanes one by one, in the order below. With a function uninterleave2(), in any form, Clang keeps
// other lanes in registers, and a loop of split_top<3, 2> for double is longer (macOS on 64-bit
// Arm).

/// Like `interleave2()` in pf_ops.h. The macro reads all lanes of x and y before it writes lo and
/// hi.
#  define INTERLEAVE2(x, y, lo, hi)                         \
    do {                                                    \
      typename Ops::Vec lo_ = {(x).a, (y).a, (x).b, (y).b}; \
      typename Ops::Vec hi_ = {(x).c, (y).c, (x).d, (y).d}; \
      lo                    = lo_;                          \
      hi                    = hi_;                          \
    } while (0)

/// Like `uninterleave2()` in pf_ops.h. The macro reads all lanes of x and y before it writes even
/// and odd.
#  define UNINTERLEAVE2(x, y, even, odd)                      \
    do {                                                      \
      typename Ops::Vec even_ = {(x).a, (x).c, (y).a, (y).c}; \
      typename Ops::Vec odd_  = {(x).b, (x).d, (y).b, (y).d}; \
      even                    = even_;                        \
      odd                     = odd_;                         \
    } while (0)

/// Transposes the 4x4 matrix with the rows r0 to r3, in place.
#  define VTRANSPOSE4(r0, r1, r2, r3)                             \
    do {                                                          \
      typename Ops::Vec col_a = {(r0).a, (r1).a, (r2).a, (r3).a}; \
      typename Ops::Vec col_b = {(r0).b, (r1).b, (r2).b, (r3).b}; \
      typename Ops::Vec col_c = {(r0).c, (r1).c, (r2).c, (r3).c}; \
      typename Ops::Vec col_d = {(r0).d, (r1).d, (r2).d, (r3).d}; \
      r0                      = col_a;                            \
      r1                      = col_b;                            \
      r2                      = col_c;                            \
      r3                      = col_d;                            \
    } while (0)

#  define SIMD_SZ 4

#  define VARCH "4xScalar"

#else  // PFFFT_SCALVEC_ENABLED

namespace {
/// The operations for one lane: the vector is the scalar.
///
/// The macros for arithmetic are the operators of the scalars, in the expressions of `pf_ops.h`.
/// The compiler fuses a product with a sum if both are in one expression, but not across functions.
/// So functions `add()` and `mul()` would give other results.
struct PF_SCALAR_OPS_1
{
  static constexpr int lanes = 1;

  using Scalar = PF_SCALAR_TYPE;
  using Vec    = Scalar;
  using Reg    = Vec;

  /// A vector and its lane.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  static constexpr int buffer_align = sizeof(Vec);
  static constexpr int stack_align  = alignof(Vec);

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return PF_SCALAR_ZERO; }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return s; }
  static ALWAYS_INLINE(Vec) sqrt(Vec x) { return ::PF_SCALAR_SQRT(x); }
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return *p; }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return *p; }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { *p = v; }
};
}  // namespace
#  define PF_OPS PF_SCALAR_OPS_1
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_OPERATORS

#  define SIMD_SZ 1

#  define VARCH "Scalar"

#endif  // PFFFT_SCALVEC_ENABLED

#endif  // PF_SCALAR_IMPL_H
