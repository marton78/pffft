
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
  and PF_SCALAR_SQRT, its square root function (math.h); pf_float.h and
  pf_double.h define vsfscalar, the scalar type.
*/

#include <math.h>

/* pffft reads and writes its callers' float buffers through pointers to
   v4sf and v4sf_union. Without may_alias, C's aliasing rules let GCC assume
   that such an access touches no object of another struct type, such as a
   caller's struct holding the buffer: where it compiled pffft together with
   the caller (a unity build, LTO), it removed the caller's writes to an
   input as dead stores and read an output's old values after the call.
   may_alias makes these types alias every type, like a char. The one-lane
   v4sf is the scalar type itself, which may access the floats of any
   object already. */
#ifndef PF_SCALAR_MAY_ALIAS
#  if defined(__GNUC__) || defined(__clang__)
#    define PF_SCALAR_MAY_ALIAS __attribute__((__may_alias__))
#  else
#    define PF_SCALAR_MAY_ALIAS
#  endif
#endif

#if !defined(SIMD_SZ) && defined(PFFFT_SCALVEC_ENABLED)
typedef struct PF_SCALAR_MAY_ALIAS {
  vsfscalar a;
  vsfscalar b;
  vsfscalar c;
  vsfscalar d;
} v4sf;

#  define SIMD_SZ 4

typedef union PF_SCALAR_MAY_ALIAS v4sf_union {
  v4sf  v;
  vsfscalar f[SIMD_SZ];
} v4sf_union;

#  define VARCH "4xScalar"
#  define VREQUIRES_ALIGN 0

  static ALWAYS_INLINE(v4sf) VZERO() {
    v4sf r = { 0.f, 0.f, 0.f, 0.f };
    return r;
  }

  static ALWAYS_INLINE(v4sf) VMUL(v4sf A, v4sf B) {
    v4sf r = { A.a * B.a, A.b * B.b, A.c * B.c, A.d * B.d };
    return r;
  }

  static ALWAYS_INLINE(v4sf) VADD(v4sf A, v4sf B) {
    v4sf r = { A.a + B.a, A.b + B.b, A.c + B.c, A.d + B.d };
    return r;
  }

  static ALWAYS_INLINE(v4sf) VMADD(v4sf A, v4sf B, v4sf C) {
    v4sf r = { A.a * B.a + C.a, A.b * B.b + C.b, A.c * B.c + C.c, A.d * B.d + C.d };
    return r;
  }

  static ALWAYS_INLINE(v4sf) VMSUB(v4sf A, v4sf B, v4sf C) {
    v4sf r = { C.a - A.a * B.a, C.b - A.b * B.b, C.c - A.c * B.c, C.d - A.d * B.d };
    return r;
  }

  static ALWAYS_INLINE(v4sf) VSUB(v4sf A, v4sf B) {
    v4sf r = { A.a - B.a, A.b - B.b, A.c - B.c, A.d - B.d };
    return r;
  }

  static ALWAYS_INLINE(v4sf) LD_PS1(vsfscalar v) {
    v4sf r = { v, v, v, v };
    return r;
  }

#  define VLOAD_UNALIGNED(ptr)  (*((v4sf*)(ptr)))

#  define VLOAD_ALIGNED(ptr)    (*((v4sf*)(ptr)))
  /* one value at a time, the floats as themselves: through the struct
     would be correct only with may_alias, which not every compiler has */
  static ALWAYS_INLINE(void) pf_scalar_vstoreu(vsfscalar *p, v4sf v) {
    p[0] = v.a; p[1] = v.b; p[2] = v.c; p[3] = v.d;
  }
#  define VSTORE_UNALIGNED(ptr, v) pf_scalar_vstoreu((vsfscalar *)(ptr), v)
  static ALWAYS_INLINE(v4sf) VDIV(v4sf A, v4sf B) {
    v4sf r = { A.a / B.a, A.b / B.b, A.c / B.c, A.d / B.d };
    return r;
  }
  static ALWAYS_INLINE(v4sf) VSQRT(v4sf A) {
    v4sf r = { PF_SCALAR_SQRT(A.a), PF_SCALAR_SQRT(A.b), PF_SCALAR_SQRT(A.c), PF_SCALAR_SQRT(A.d) };
    return r;
  }

#  define VALIGNED(ptr) ((((uintptr_t)(ptr)) & (sizeof(v4sf)-1) ) == 0)


  /* INTERLEAVE2() */
  #define INTERLEAVE2( A, B, C, D) \
  do { \
    v4sf Cr = { A.a, B.a, A.b, B.b }; \
    v4sf Dr = { A.c, B.c, A.d, B.d }; \
    C = Cr; \
    D = Dr; \
  } while (0)


  /* UNINTERLEAVE2() */
  #define UNINTERLEAVE2(A, B, C, D) \
  do { \
    v4sf Cr = { A.a, A.c, B.a, B.c }; \
    v4sf Dr = { A.b, A.d, B.b, B.d }; \
    C = Cr; \
    D = Dr; \
  } while (0)


  /* VTRANSPOSE4() */
  #define VTRANSPOSE4(A, B, C, D) \
  do { \
    v4sf Ar = { A.a, B.a, C.a, D.a }; \
    v4sf Br = { A.b, B.b, C.b, D.b }; \
    v4sf Cr = { A.c, B.c, C.c, D.c }; \
    v4sf Dr = { A.d, B.d, C.d, D.d }; \
    A = Ar; \
    B = Br; \
    C = Cr; \
    D = Dr; \
  } while (0)


  /* VSWAPHL() */
  static ALWAYS_INLINE(v4sf) VSWAPHL(v4sf A, v4sf B) {
    v4sf r = { B.a, B.b, A.c, A.d };
    return r;
  }


  /* A with lane 0 replaced by the scalar f */
  static ALWAYS_INLINE(v4sf) scalvec_set_lane0(v4sf A, vsfscalar f) {
    A.a = f;
    return A;
  }
#  define VSET_LANE0(a,f) scalvec_set_lane0(a, f)


  /* reverse/flip all floats */
  static ALWAYS_INLINE(v4sf) VREV_S(v4sf A) {
    v4sf r = { A.d, A.c, A.b, A.a };
    return r;
  }

  /* reverse/flip complex floats */
  static ALWAYS_INLINE(v4sf) VREV_C(v4sf A) {
    v4sf r = { A.c, A.d, A.a, A.b };
    return r;
  }

#endif


#if !defined(SIMD_SZ)
typedef vsfscalar v4sf;

#  define SIMD_SZ 1

typedef union PF_SCALAR_MAY_ALIAS v4sf_union {
  v4sf  v;
  vsfscalar f[SIMD_SZ];
} v4sf_union;

#  define VARCH "Scalar"
#  define VREQUIRES_ALIGN 0
#  define VZERO() PF_SCALAR_ZERO
#  define VMUL(a,b) ((a)*(b))
#  define VADD(a,b) ((a)+(b))
#  define VMADD(a,b,c) ((a)*(b)+(c))
#  define VMSUB(a,b,c) ((c)-(a)*(b))
#  define VSUB(a,b) ((a)-(b))
#  define LD_PS1(p) (p)
#  define VLOAD_UNALIGNED(ptr)  (*(ptr))
#  define VLOAD_ALIGNED(ptr)    (*(ptr))
#  define VSTORE_UNALIGNED(ptr, v) (*(ptr) = (v))
#  define VDIV(a,b) ((a)/(b))
#  define VSQRT(a) PF_SCALAR_SQRT(a)
#  define VALIGNED(ptr) ((((uintptr_t)(ptr)) & (sizeof(vsfscalar)-1) ) == 0)

#endif

