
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
  RISC-V Vector (RVV 1.0) support macros: four lanes of GCC's vector types
  (vector_size), which the compiler lowers to RVV instructions
  (vfadd.vv/vfmul.vv/vfmadd.vv/...).

  The body of pf_rvv_float.h and pf_rvv_double.h, which include it once.
  They define, for their precision:
    PF_RVV_SCALAR      the type of a lane (float, double)
    PF_RVV_LANE_INT    an integer type of the same size, for shuffle masks
    PF_RVV_BYTES       the size of a vector, four lanes
    PF_RVV_LANE_ALIGN  the alignment of a vector: that of one lane
    PF_RVV_ALIGN_MASK  PF_RVV_BYTES - 1, for VALIGNED()
    PF_RVV_ZERO        the zero literal
    PF_RVV_SQRT        the square root of a lane (a GCC/Clang builtin)
*/
#if !defined(SIMD_SZ) && !defined(PFFFT_SIMD_DISABLE) && defined(__riscv_vector)
typedef PF_RVV_SCALAR   v4sf __attribute__((vector_size(PF_RVV_BYTES), aligned(PF_RVV_LANE_ALIGN)));
typedef PF_RVV_LANE_INT v4si __attribute__((vector_size(PF_RVV_BYTES), aligned(PF_RVV_LANE_ALIGN)));

#  define SIMD_SZ 4

PF_LOCAL_TYPES_BEGIN
typedef union PF_MAY_ALIAS v4sf_union {
  v4sf          v;
  PF_RVV_SCALAR f[SIMD_SZ];
} v4sf_union;
PF_LOCAL_TYPES_END

/* a vector from its lanes: a compound literal in C; C++ has none (only as
 * an extension, which -pedantic warns about), but initializes vector types
 * from a list */
#ifdef __cplusplus
#  define PF_RVV_VEC4(type, a, b, c, d)  (type{(a), (b), (c), (d)})
#else
#  define PF_RVV_VEC4(type, a, b, c, d)  (PF_LITERAL(type){(a), (b), (c), (d)})
#endif

/* Both clang and recent GCC accept __builtin_shufflevector; older GCC
 * only ships __builtin_shuffle. Pick whichever is available. GCC < 10 has
 * no __has_builtin at all, so it must not appear in the same #if as the
 * defined() check. */
#if defined(__has_builtin)
#  if __has_builtin(__builtin_shufflevector)
#    define PF_RVV_HAVE_SHUFFLEVECTOR 1
#  endif
#endif
#ifdef PF_RVV_HAVE_SHUFFLEVECTOR
/* a and b without parentheses, here and in the macros that pass them on:
 * with them, GCC warns in a template that a variable given as a or b is set
 * but not used */
#  define PF_RVV_SHUF4(a, b, i0, i1, i2, i3) \
     __builtin_shufflevector(a, b, i0, i1, i2, i3)
#else
#  define PF_RVV_SHUF4(a, b, i0, i1, i2, i3) \
     __builtin_shuffle(a, b, PF_RVV_VEC4(v4si, i0, i1, i2, i3))
#endif

#  define VARCH "RVV"
#  define VREQUIRES_ALIGN 0
#  define VZERO()       PF_RVV_VEC4(v4sf, PF_RVV_ZERO, PF_RVV_ZERO, PF_RVV_ZERO, PF_RVV_ZERO)
#  define VMUL(a,b)     ((a) * (b))
#  define VADD(a,b)     ((a) + (b))
#  define VSUB(a,b)     ((a) - (b))
#  define VMADD(a,b,c)  ((a) * (b) + (c))
#  define VMSUB(a,b,c)  ((c) - (a) * (b))
#  define LD_PS1(p)     PF_RVV_VEC4(v4sf, (p), (p), (p), (p))
#  define VLOAD_UNALIGNED(ptr)  (*(const v4sf *)(ptr))
#  define VLOAD_ALIGNED(ptr)    (*(const v4sf *)(ptr))
#  define VSTORE_UNALIGNED(ptr, v)  (*(v4sf *)(ptr) = (v))
#  define VDIV(a,b)     ((a) / (b))
/* no operator for the square root: lane by lane */
static ALWAYS_INLINE(v4sf) pf_rvv_sqrt(v4sf a) {
  a[0] = PF_RVV_SQRT(a[0]); a[1] = PF_RVV_SQRT(a[1]);
  a[2] = PF_RVV_SQRT(a[2]); a[3] = PF_RVV_SQRT(a[3]);
  return a;
}
#  define VSQRT(a)      pf_rvv_sqrt(a)

/* INTERLEAVE2: {a0,a1,a2,a3},{b0,b1,b2,b3} -> {a0,b0,a1,b1},{a2,b2,a3,b3} */
#  define INTERLEAVE2(in1, in2, out1, out2) do {                        \
    v4sf in1__ = (in1), in2__ = (in2);                                  \
    out1 = PF_RVV_SHUF4(in1__, in2__, 0, 4, 1, 5);                      \
    out2 = PF_RVV_SHUF4(in1__, in2__, 2, 6, 3, 7);                      \
  } while (0)

/* UNINTERLEAVE2: {a0,a1,a2,a3},{b0,b1,b2,b3} -> {a0,a2,b0,b2},{a1,a3,b1,b3} */
#  define UNINTERLEAVE2(in1, in2, out1, out2) do {                      \
    v4sf in1__ = (in1), in2__ = (in2);                                  \
    out1 = PF_RVV_SHUF4(in1__, in2__, 0, 2, 4, 6);                      \
    out2 = PF_RVV_SHUF4(in1__, in2__, 1, 3, 5, 7);                      \
  } while (0)

#  define VTRANSPOSE4(x0, x1, x2, x3) do {                              \
    v4sf r0__ = (x0), r1__ = (x1), r2__ = (x2), r3__ = (x3);            \
    v4sf t0__ = PF_RVV_SHUF4(r0__, r1__, 0, 4, 1, 5);                   \
    v4sf t1__ = PF_RVV_SHUF4(r0__, r1__, 2, 6, 3, 7);                   \
    v4sf t2__ = PF_RVV_SHUF4(r2__, r3__, 0, 4, 1, 5);                   \
    v4sf t3__ = PF_RVV_SHUF4(r2__, r3__, 2, 6, 3, 7);                   \
    x0 = PF_RVV_SHUF4(t0__, t2__, 0, 1, 4, 5);                          \
    x1 = PF_RVV_SHUF4(t0__, t2__, 2, 3, 6, 7);                          \
    x2 = PF_RVV_SHUF4(t1__, t3__, 0, 1, 4, 5);                          \
    x3 = PF_RVV_SHUF4(t1__, t3__, 2, 3, 6, 7);                          \
  } while (0)

/* VSWAPHL(a,b) -> {b0, b1, a2, a3} */
#  define VSWAPHL(a, b)  PF_RVV_SHUF4(b, a, 0, 1, 6, 7)

/* a with lane 0 replaced by the scalar f */
static ALWAYS_INLINE(v4sf) pf_rvv_set_lane0(v4sf a, PF_RVV_SCALAR f) {
  a[0] = f;
  return a;
}
#  define VSET_LANE0(a,f) pf_rvv_set_lane0(a, f)

/* reverse/flip all lanes */
#  define VREV_S(a)      PF_RVV_SHUF4(a, a, 3, 2, 1, 0)
/* reverse/flip complex values (swap the two pairs) */
#  define VREV_C(a)      PF_RVV_SHUF4(a, a, 2, 3, 0, 1)

/* Both load paths happen to be safe for any pointer aligned to one lane
 * (the typedef requests only aligned(PF_RVV_LANE_ALIGN)). We still report
 * v4sf-sized alignment here so the --test-simd self-test sees a mix of
 * aligned and unaligned addresses, matching the SSE/AVX convention. */
#  define VALIGNED(ptr) ((((uintptr_t)(ptr)) & PF_RVV_ALIGN_MASK) == 0)

#endif
