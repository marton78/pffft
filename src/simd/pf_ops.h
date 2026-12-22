/* The operations of a SIMD backend as functions of a struct.

   A backend's header defines a struct, named after the instruction set,
   the scalar and the lanes (AvxF64x4), and says which one it is in PF_OPS.
   pf_float.h and pf_double.h include this file then. The struct has

     Scalar, Vec            the types; code that is a template of the layout
                            names the vector type as a member and never
                            deduces it (pffft_layout.hpp says why)
     zero(), set1(s)        all lanes 0, all lanes s
     add, sub, mul(a, b)
     madd(a, b, c)          a*b + c, rounded once where the target has FMA
     nmadd(a, b, c)         c - a*b, likewise
     load(p), loadu(p)      from an address aligned as aligned() says, from
                            any address
     aligned(p)             whether the transforms take a buffer at p
     swap_hl(a, b)          the lower half of b and the upper half of a
     interleave2(a, b, lo, hi)
                            lo = [a0 b0 a1 b1 ...], hi the same of the upper
                            halves
     uninterleave2(a, b, even, odd)
                            the inverse

   and with four lanes

     transpose4(r0, .., r3) the 4x4 matrix of these rows, in place
     set_lane0(a, s)        a with s in lane 0
     reverse(a)             [a3 a2 a1 a0]
     reverse_pairs(a)       [a2 a3 a0 a1]

   or with eight

     transpose8(r0, .., r7) the 8x8 matrix of these rows, in place
     load_transpose8(p, st, r0, .., r7)
                            the same of the vectors at p, p + st, ...,
                            p + 7*st
     store_transpose8(p, st, r0, .., r7)
                            the transposed rows to these places

   All are static and always inlined. They take vectors by value, and their
   outputs, where they have several, as references. A vector passed by value
   may come from the place of an output; load_transpose8 reads memory, which
   its outputs must not be in. set1 takes the scalar as the backend's
   compilers do best with, by value or, where it is a load that fills all
   lanes, by reference.

   A backend may have more functions, with macros in its own header (the
   pairs of pf_avx_double.h).

   The struct is in an unnamed namespace: every file that is compiled with
   flags of its own has its own.

   The code shared by the backends writes the macros below, not the
   functions, because the one-lane scalar code (pf_scalar_impl.h) has to
   define them as expressions: Clang fuses a multiply and an add that stand
   in one expression, but not across a function's boundary, so functions
   would change its results. Ops is the struct above, or, in a template of
   the layout L, its member L::Ops. */
#ifndef PF_OPS_H
#define PF_OPS_H

namespace {
using Ops = PF_OPS;
}

#define VZERO()            Ops::zero()
#define LD_PS1(s)          Ops::set1(s)
#define VADD(a, b)         Ops::add(a, b)
#define VSUB(a, b)         Ops::sub(a, b)
#define VMUL(a, b)         Ops::mul(a, b)
#define VMADD(a, b, c)     Ops::madd(a, b, c)
#define VMSUB(a, b, c)     Ops::nmadd(a, b, c) /* c - a*b, whatever its name says */
#define VLOAD_ALIGNED(p)   Ops::load(p)
#define VLOAD_UNALIGNED(p) Ops::loadu(p)
#define VALIGNED(p)        Ops::aligned(p)
#define VSWAPHL(a, b)      Ops::swap_hl(a, b)
#define VSET_LANE0(a, s)   Ops::set_lane0(a, s)
#define VREV_S(a)          Ops::reverse(a)
#define VREV_C(a)          Ops::reverse_pairs(a)

#define VTRANSPOSE4(r0, r1, r2, r3) Ops::transpose4(r0, r1, r2, r3)

/* a and b are often two loads. Microsoft's ABI evaluates the arguments of a
   call from right to left; the first load comes first there too. */
#define PF_OPS_IN_ORDER(op, a, b, out0, out1)    \
  do {                                           \
    const typename Ops::Vec in_order_a = (a);    \
    const typename Ops::Vec in_order_b = (b);    \
    Ops::op(in_order_a, in_order_b, out0, out1); \
  } while (0)
#define INTERLEAVE2(a, b, lo, hi)      PF_OPS_IN_ORDER(interleave2, a, b, lo, hi)
#define UNINTERLEAVE2(a, b, even, odd) PF_OPS_IN_ORDER(uninterleave2, a, b, even, odd)

#define VLOAD_TRANSPOSE8(p, st, r0, r1, r2, r3, r4, r5, r6, r7) \
  Ops::load_transpose8(p, st, r0, r1, r2, r3, r4, r5, r6, r7)
#define VSTORE_TRANSPOSE8(p, st, r0, r1, r2, r3, r4, r5, r6, r7) \
  Ops::store_transpose8(p, st, r0, r1, r2, r3, r4, r5, r6, r7)

#endif
