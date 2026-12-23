
/* Copyright (c) 2013  Julien Pommier ( pommier@modartt.com )
   Copyright (c) 2020  Hayati Ayguen ( h_ayguen@web.de )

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
  fallback mode(s) for situations where SSE/AVX/NEON/Altivec are not available, use scalar mode instead

  The body of pf_scalar_float.h and pf_scalar_double.h, which include it
  once. They define PF_SCALAR_ZERO, the zero literal of their precision,
  PF_SCALAR_SQRT, its square root function (math.h), and PF_SCALAR_OPS and
  PF_SCALAR_OPS_1, the names of the structs with the operations on four lanes
  and on one; pf_float.h and pf_double.h define vsfscalar, the scalar type.
*/

#include <math.h>

/* PF_MAY_ALIAS on the structs and unions below. The one-lane v4sf is the
   scalar type itself, which may access the floats of any object already. */
#include "pf_may_alias.h"

/* Four lanes in a struct of four scalars: the operations as pf_ops.h
   describes them. A lane's multiply and add stand in one expression in madd
   and nmadd only, so only there does contraction within an expression fuse
   them. */
#if !defined(SIMD_SZ) && defined(PFFFT_SCALVEC_ENABLED)
namespace {
struct PF_SCALAR_OPS
{
  using Scalar = vsfscalar;
  struct PF_MAY_ALIAS Vec
  {
    Scalar a, b, c, d;
  };

  static ALWAYS_INLINE(Vec) zero() { return {0, 0, 0, 0}; }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return {s, s, s, s}; }
  static ALWAYS_INLINE(Vec) add(Vec x, Vec y)
  {
    return {x.a + y.a, x.b + y.b, x.c + y.c, x.d + y.d};
  }
  static ALWAYS_INLINE(Vec) sub(Vec x, Vec y)
  {
    return {x.a - y.a, x.b - y.b, x.c - y.c, x.d - y.d};
  }
  static ALWAYS_INLINE(Vec) mul(Vec x, Vec y)
  {
    return {x.a * y.a, x.b * y.b, x.c * y.c, x.d * y.d};
  }
  static ALWAYS_INLINE(Vec) madd(Vec x, Vec y, Vec z)
  {
    return {x.a * y.a + z.a, x.b * y.b + z.b, x.c * y.c + z.c, x.d * y.d + z.d};
  }
  static ALWAYS_INLINE(Vec) nmadd(Vec x, Vec y, Vec z)
  {
    return {z.a - x.a * y.a, z.b - x.b * y.b, z.c - x.c * y.c, z.d - x.d * y.d};
  }
  static ALWAYS_INLINE(Vec) div(Vec x, Vec y)
  {
    return {x.a / y.a, x.b / y.b, x.c / y.c, x.d / y.d};
  }
  static ALWAYS_INLINE(Vec) sqrt(Vec x)
  {
    return {::PF_SCALAR_SQRT(x.a), ::PF_SCALAR_SQRT(x.b), ::PF_SCALAR_SQRT(x.c),
            ::PF_SCALAR_SQRT(x.d)};
  }

  /* one value at a time, the scalars as themselves: through the struct it
     would be correct only with may_alias, which not every compiler has */
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return {p[0], p[1], p[2], p[3]}; }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return load(p); }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v)
  {
    p[0] = v.a;
    p[1] = v.b;
    p[2] = v.c;
    p[3] = v.d;
  }
  static ALWAYS_INLINE(bool) aligned(const void* p)
  {
    return ((uintptr_t) p & (sizeof(Vec) - 1)) == 0;
  }

  static ALWAYS_INLINE(Vec) swap_hl(Vec x, Vec y) { return {y.a, y.b, x.c, x.d}; }
  static ALWAYS_INLINE(Vec) set_lane0(Vec x, Scalar s) { return {s, x.b, x.c, x.d}; }
  static ALWAYS_INLINE(Vec) reverse(Vec x) { return {x.d, x.c, x.b, x.a}; }
  static ALWAYS_INLINE(Vec) reverse_pairs(Vec x) { return {x.c, x.d, x.a, x.b}; }
};
} /* namespace */
#  define PF_OPS PF_SCALAR_OPS
using v4sf = PF_SCALAR_OPS::Vec;

/* The operations with several outputs are macros here, not functions of the
   struct: the lanes are read where the arguments are, often in memory, one by
   one in the order below. With uninterleave2 as a function, in any form, Clang
   keeps other lanes in registers: on arm64 macOS a loop of split_top<3, 2>
   with doubles grows from 150 to 182 instructions. */
#  define INTERLEAVE2(x, y, lo, hi)                         \
    do {                                                    \
      typename Ops::Vec lo_ = {(x).a, (y).a, (x).b, (y).b}; \
      typename Ops::Vec hi_ = {(x).c, (y).c, (x).d, (y).d}; \
      lo                    = lo_;                          \
      hi                    = hi_;                          \
    } while (0)
#  define UNINTERLEAVE2(x, y, even, odd)                      \
    do {                                                      \
      typename Ops::Vec even_ = {(x).a, (x).c, (y).a, (y).c}; \
      typename Ops::Vec odd_  = {(x).b, (x).d, (y).b, (y).d}; \
      even                    = even_;                        \
      odd                     = odd_;                         \
    } while (0)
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

/* in the unnamed namespace in every file, not only where PF_LOCAL_TYPES_BEGIN
   opens it: the type of v is in one */
namespace {
typedef union PF_MAY_ALIAS v4sf_union {
  v4sf      v;
  vsfscalar f[SIMD_SZ];
} v4sf_union;
} /* namespace */

#  define VARCH "4xScalar"
#  define VREQUIRES_ALIGN 0

#endif


/* One lane: the vector is the scalar. The arithmetic is that of the scalars,
   written by pf_ops.h as expressions: the compiler fuses a multiply and an
   add that stand in one expression, but not across functions, so add and mul
   as functions would give other results. */
#if !defined(SIMD_SZ)
namespace {
struct PF_SCALAR_OPS_1
{
  using Scalar = vsfscalar;
  using Vec    = Scalar;

  static ALWAYS_INLINE(Vec) zero() { return PF_SCALAR_ZERO; }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return s; }
  static ALWAYS_INLINE(Vec) sqrt(Vec x) { return ::PF_SCALAR_SQRT(x); }
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return *p; }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return *p; }
  static ALWAYS_INLINE(void) storeu(Scalar* p, Vec v) { *p = v; }
  static ALWAYS_INLINE(bool) aligned(const void* p)
  {
    return ((uintptr_t) p & (sizeof(Vec) - 1)) == 0;
  }
};
} /* namespace */
#  define PF_OPS PF_SCALAR_OPS_1
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_OPERATORS
using v4sf = PF_SCALAR_OPS_1::Vec;

#  define SIMD_SZ 1

PF_LOCAL_TYPES_BEGIN
typedef union PF_MAY_ALIAS v4sf_union {
  v4sf  v;
  vsfscalar f[SIMD_SZ];
} v4sf_union;
PF_LOCAL_TYPES_END

#  define VARCH "Scalar"
#  define VREQUIRES_ALIGN 0

#endif
