/* The operations of a SIMD backend as functions of a struct.

   A backend's header defines a struct, named after the instruction set,
   the scalar and the lanes (AvxF64x4), and says which one it is in PF_OPS.
   pf_float.h and pf_double.h include this file then. Two headers define a
   struct with eight lanes (pf_avx_float.h, pf_avx512_double.h) and say its name
   in PF_OPS_EIGHT. The translation unit then has two structs: PF_OPS_EIGHT,
   and PF_OPS with four lanes, which another header defines. A struct has

     Scalar, Vec            the types; code that is a template of the layout
                            names the vector type as a member and never
                            deduces it (pffft_layout.hpp says why)
     Reg                    the type of a local variable that holds a vector.
                            Vec and Reg are the same vector type and may differ
                            in alignment only:
                            - Vec is the type of a vector in memory. Every
                              pointer or reference to a buffer uses Vec. The
                              alignment of Vec is at most buffer_align.
                            - Reg is Vec in most backends. In the float
                              backends of NEON on 64-bit Arm and of WebAssembly
                              it is the compiler's own type, whose alignment is
                              larger than that of Vec.
                            The two possible mistakes:
                            - A pointer or reference to Reg that points into a
                              buffer is undefined behaviour in these two
                              backends. Clang refuses most such arguments of
                              functions (-Werror=align-mismatch), but no
                              initialisations. The alignment sanitizer finds
                              the mistake when it runs test_pffft_align16.
                            - A local variable of type Vec gives correct
                              results, but can make a loop slower: GCC then
                              copies values between registers. No test finds
                              this mistake
     Union                  a vector v and its lanes f[lanes], for access to
                            single lanes (PF_MAY_ALIAS). The code writes one
                            member and reads the other. The C++ standard does
                            not define this, but GCC and Clang do
     lanes                  the number of lanes; the header has it in SIMD_SZ
                            too, for the preprocessor
     buffer_align           the alignment, in bytes, that the input, the output
                            and the work array of a transform must have. It is a
                            multiple of the alignments of Vec and of Union
                            (pffft_layout.hpp checks this)
     stack_align            the alignment of an array of Vec on the stack, in
                            bytes: that of Vec, or more where Vec has less
                            than its registers (the AVX vectors, and float with
                            NEON on 64-bit Arm and with WebAssembly)
     zero(), set1(s)        all lanes 0, all lanes s
     add, sub, mul(a, b)
     madd(a, b, c)          a*b + c. How often the result is rounded depends on
                            the backend:
                            - once, if the backend calls an FMA instruction by
                              its intrinsic (x86 with FMA, 64-bit Arm, 32-bit
                              Arm with VFPv4, Helium, AltiVec);
                            - twice, if there is no FMA instruction (x86
                              without FMA, 32-bit Arm without VFPv4,
                              WebAssembly);
                            - as the engine chooses, with WebAssembly's relaxed
                              SIMD;
                            - as the compiler chooses, by its target and its
                              mode of contraction (-ffp-contract), if the
                              backend writes the expression a*b + c. The
                              scalar and the RISC-V backends do.
                            Some backends have no madd and nmadd (see
                            PF_OPS_ARITHMETIC below). In these backends, the
                            list describes VMADD and VMSUB.
                            tests/test_fused_rounding.c tests the first case.
     nmadd(a, b, c)         c - a*b, rounded like madd
     load(p), loadu(p)      from the lanes at p. p must be aligned
                            - for load, to buffer_align bytes;
                            - for loadu, as a scalar only
     swap_hl(a, b)          the lower half of b and the upper half of a
     interleave2(a, b, lo, hi)
                            lo = [a0 b0 a1 b1 ...], hi the same of the upper
                            halves
     uninterleave2(a, b, even, odd)
                            the inverse

   for float with four lanes, which the mixers (pf_mixer.cpp) use too

     div(a, b), sqrt(a)
     storeu(p, v)           to the lanes at p, which must be aligned as a scalar
                            only

   with four lanes

     transpose4(r0, .., r3) the 4x4 matrix of these rows, in place
     set_lane0(a, s)        a with s in lane 0
     reverse(a)             [a3 a2 a1 a0]
     reverse_pairs(a)       [a2 a3 a0 a1]

   where the passes of the transforms can prefetch their output (x86;
   fft/pass_policy.hpp says why not in every backend)

     prefetch(p)            a prefetch of the line at p, which need not be in
                            an array

   or with eight

     load_transpose8(p, st, r0, .., r7)
                            the transposed 8x8 matrix of the rows at p,
                            p + st, ..., p + 7*st (st in vectors)
     store_transpose8(p, st, r0, .., r7)
                            the transposed rows to these places

   Where a register holds two vectors, the wide kernels (L::wide, see
   fft/butterflies.hpp) need the struct Wide in the backend's:

     Vec, Index             the register [lo | hi] of two four-lane vectors,
                            and the indices of permute
     add, sub, mul(a, b)
     madd(a, b, c), msub(a, b, c), nmadd(a, b, c)
                            a*b + c, a*b - c, c - a*b, each rounded once
     load1(p), set1(s)      all lanes *p, loaded from memory; all lanes s
     load(p), store(p, v)   both vectors at p, which must be aligned as a scalar
                            only
     load2(lo, hi), store2(lo, hi, v)
                            the vectors at two places
     lohi(a, b), hilo(a, b), swap(a)
                            [a.lo | b.hi], [a.hi | b.lo], [a.hi | a.lo]
     permute(v, interleave_index())
                            [re | im] of four complex numbers in the order
                            of interleave2(re, im)
     prefetchw(p)           a prefetch of the line at p for writing
     l1_way_bytes           the bytes of one way of the L1 data cache of the
                            cores whose 256-bit stores need it (see Cplx8)

   All are static and always inlined. They take vectors by value (but see
   PF_OPS_SHUFFLES below), and their outputs, where they have several, as
   references. A vector passed by value may come from the place of an output;
   load_transpose8 reads memory, which its outputs must not be in. set1 takes
   the scalar as the backend's compilers do best with, by value or, where it
   is a load that fills all lanes, by reference.

   A backend may have functions besides these, as pf_avx_double.h has for pairs
   of doubles. Its member pair_access says where the kernels use them.

   How the macros of the arithmetic (VZERO, LD_PS1, VADD, VSUB, VMUL, VDIV,
   VMADD, VMSUB) use the struct is the backend's choice, whichever keeps the
   results and gives the shorter loops: PF_OPS_ARITHMETIC is

     PF_ARITHMETIC_CALLS     (if not defined) calls of the functions above
     PF_ARITHMETIC_NO_MADD   the same, but for backends without FMA: there is
                             no madd and no nmadd, VMADD and VMSUB are an add
                             or sub of a mul. The arguments of a function are
                             computed before its body, so madd would have the c
                             of a*b + c, often a product or a load itself,
                             before a*b; Clang keeps the order, and with SSE
                             some loops of radix 5 get longer
     PF_ARITHMETIC_HALVES    for a Vec of two registers, {lo, hi}: in place of
                             zero, set1, add, sub, mul, madd and nmadd there
                             are half_set1, half_add, half_sub, half_mul,
                             half_madd and half_nmadd for one register, and a
                             macro makes the vector of two calls (there is no
                             VDIV). So an expression of several operations is
                             computed for lo first, then for hi, and the result
                             is stored half by half. With functions of whole
                             vectors GCC addresses the arrays of the real
                             kernels in another way, and some loops get up to
                             11% longer. The macros write their arguments
                             twice, so these must not have side effects
     PF_ARITHMETIC_OPERATORS for a Vec with the operators + - * / of the
                             compiler: the macros are expressions of these,
                             for any number of lanes, and of the arithmetic
                             above only zero and set1 are functions. The
                             compiler decides which products it fuses with an
                             add, by the expression that they stand in, so
                             functions would give other results

   How the macros of interleave2 and uninterleave2 call the functions is the
   backend's choice too, whichever gives the shorter loops: PF_OPS_SHUFFLES is

     PF_SHUFFLES_IN_ORDER   (if not defined) both inputs are evaluated first, a
                            before b; the function writes the outputs in place
     PF_SHUFFLES_OUT_LAST   the same, but the addresses of the outputs are
                            evaluated after the operation, and the first
                            output is written first
     PF_SHUFFLES_DIRECT     the inputs are passed on as they are written, to
                            functions that take const references. For shuffles
                            that go through memory, or that load a pair of
                            registers half by half: a vector in memory is loaded
                            just before it is stored there, not both before the
                            first store, and the function chooses the order of
                            the halves. It may write an output only after it has
                            read both inputs

   Both settings hold for all structs of a file. A struct with eight lanes says
   in its members arithmetic and shuffles which values it needs, and the
   compilation fails if the file has others.

   A backend can also keep a macro of its own for interleave2, uninterleave2
   or transpose4, where every form of the function makes a loop longer: its
   header defines INTERLEAVE2, UNINTERLEAVE2 or VTRANSPOSE4, and the struct
   does not have that function.

   The struct is in an unnamed namespace: every file that is compiled with
   flags of its own has its own.

   The code shared by the backends writes the macros below (VADD(a, b)), not
   the functions (Ops::add(a, b)), because add is not the same thing for all
   of them. With one lane and on RISC-V it is an operator, which must stand
   in one expression with the multiply for the compiler to fuse the two, so
   a function would change the results. Where a vector is two registers it is
   two operations in one expression, and without FMA the order in which madd
   evaluates its arguments counts; there functions of whole vectors make
   some loops longer. PF_OPS_ARITHMETIC and PF_OPS_SHUFFLES are macros of
   the file, not members of the struct, for the same reason: choosing by the
   struct would put a function between the macro and the operation.

   The macros use the Ops in scope: a template of the layout L has L::Ops as
   its member Ops, other code says using Ops = PF_OPS. There is none at file
   scope, so that a template without the member does not compile, instead of
   taking the file's. */
#ifndef PF_OPS_H
#define PF_OPS_H

#ifndef PF_OPS_ARITHMETIC
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_CALLS
#endif

#ifndef PF_OPS_SHUFFLES
#  define PF_OPS_SHUFFLES PF_SHUFFLES_IN_ORDER
#endif

static_assert(PF_OPS::lanes == SIMD_SZ, "SIMD_SZ is not the number of lanes");
#ifdef PF_OPS_EIGHT
static_assert(PF_OPS_EIGHT::arithmetic == PF_OPS_ARITHMETIC && PF_OPS_EIGHT::shuffles == PF_OPS_SHUFFLES,
              "the macros below do not suit the struct with eight lanes");
#endif

/* the types by their old names, for code that is not a template of a layout
   (pf_mixer.cpp) */
using v4sf       = PF_OPS::Reg;
using v4sf_union = PF_OPS::Union;

/* VMSUB is c - a*b, whatever its name says */
#if PF_OPS_ARITHMETIC == PF_ARITHMETIC_HALVES
#  define PF_OPS_PAIR(lo, hi) (typename Ops::Vec{lo, hi})
#  define VZERO()             PF_OPS_PAIR(Ops::half_set1(0), Ops::half_set1(0))
#  define LD_PS1(s)           PF_OPS_PAIR(Ops::half_set1(s), Ops::half_set1(s))
#  define VADD(a, b) PF_OPS_PAIR(Ops::half_add((a).lo, (b).lo), Ops::half_add((a).hi, (b).hi))
#  define VSUB(a, b) PF_OPS_PAIR(Ops::half_sub((a).lo, (b).lo), Ops::half_sub((a).hi, (b).hi))
#  define VMUL(a, b) PF_OPS_PAIR(Ops::half_mul((a).lo, (b).lo), Ops::half_mul((a).hi, (b).hi))
#  define VMADD(a, b, c) \
    PF_OPS_PAIR(Ops::half_madd((a).lo, (b).lo, (c).lo), Ops::half_madd((a).hi, (b).hi, (c).hi))
#  define VMSUB(a, b, c) \
    PF_OPS_PAIR(Ops::half_nmadd((a).lo, (b).lo, (c).lo), Ops::half_nmadd((a).hi, (b).hi, (c).hi))
#else
#  define VZERO()   Ops::zero()
#  define LD_PS1(s) Ops::set1(s)
#  if PF_OPS_ARITHMETIC == PF_ARITHMETIC_OPERATORS
#    define VADD(a, b)     ((a) + (b))
#    define VSUB(a, b)     ((a) - (b))
#    define VMUL(a, b)     ((a) * (b))
#    define VDIV(a, b)     ((a) / (b))
#    define VMADD(a, b, c) ((a) * (b) + (c))
#    define VMSUB(a, b, c) ((c) - (a) * (b))
#  else
#    define VADD(a, b) Ops::add(a, b)
#    define VSUB(a, b) Ops::sub(a, b)
#    define VMUL(a, b) Ops::mul(a, b)
#    define VDIV(a, b) Ops::div(a, b)
#    if PF_OPS_ARITHMETIC == PF_ARITHMETIC_CALLS
#      define VMADD(a, b, c) Ops::madd(a, b, c)
#      define VMSUB(a, b, c) Ops::nmadd(a, b, c)
#    elif PF_OPS_ARITHMETIC == PF_ARITHMETIC_NO_MADD
#      define VMADD(a, b, c) Ops::add(Ops::mul(a, b), c)
#      define VMSUB(a, b, c) Ops::sub(c, Ops::mul(a, b))
#    else
#      error "PF_OPS_ARITHMETIC has none of the four values"
#    endif
#  endif
#endif

/* a scalar f times a vector v: f*v, c + f*v and c - f*v */
#define SVMUL(f, v)     VMUL(LD_PS1(f), v)
#define SVMADD(f, v, c) VMADD(LD_PS1(f), v, c)
#define SVMSUB(f, v, c) VMSUB(LD_PS1(f), v, c)

/* The complex products a *= b and a *= conj(b). ar and br are vectors of real parts, ai and bi of
   imaginary parts. As functions, they make some loops of the passes up to 8% longer: GCC for
   64-bit Arm and Clang with SSE2, both for double. */
#define VCPLXMUL(ar, ai, br, bi)               \
  do {                                         \
    const typename Ops::Reg t_ = VMUL(ar, bi); \
    ar = VMSUB(ai, bi, VMUL(ar, br));          \
    ai = VMADD(ai, br, t_);                    \
  } while (0)
#define VCPLXMULCONJ(ar, ai, br, bi)           \
  do {                                         \
    const typename Ops::Reg t_ = VMUL(ai, bi); \
    ai = VMSUB(ar, bi, VMUL(ai, br));          \
    ar = VMADD(ar, br, t_);                    \
  } while (0)

/* whether the transforms of this struct take a buffer at p */
namespace {
template <class OpsT> ALWAYS_INLINE(bool) is_aligned(const void* p)
{
  return (uintptr_t) p % OpsT::buffer_align == 0;
}
} /* namespace */
#define VALIGNED(p) is_aligned<Ops>(p)

#define VLOAD_ALIGNED(p)       Ops::load(p)
#define VLOAD_UNALIGNED(p)     Ops::loadu(p)
#define VSWAPHL(a, b)          Ops::swap_hl(a, b)
#define VSET_LANE0(a, s)       Ops::set_lane0(a, s)
#define VREV_S(a)              Ops::reverse(a)
#define VREV_C(a)              Ops::reverse_pairs(a)
#define VSTORE_UNALIGNED(p, v) Ops::storeu(p, v)
#define VSQRT(a)               Ops::sqrt(a)

/* the operations with several outputs, where the backend has no macro */
#ifndef VTRANSPOSE4
/* The function gets vectors of the macro's own: where the rows are elements
   of an array and it gets their addresses, GCC keeps more of the array on the
   stack. */
#  define VTRANSPOSE4(r0, r1, r2, r3)              \
    do {                                           \
      typename Ops::Reg row_0 = (r0);              \
      typename Ops::Reg row_1 = (r1);              \
      typename Ops::Reg row_2 = (r2);              \
      typename Ops::Reg row_3 = (r3);              \
      Ops::transpose4(row_0, row_1, row_2, row_3); \
      r0 = row_0;                                  \
      r1 = row_1;                                  \
      r2 = row_2;                                  \
      r3 = row_3;                                  \
    } while (0)
#endif

/* a and b are often two loads. Microsoft's ABI evaluates the arguments of a
   call from right to left; except with PF_SHUFFLES_DIRECT, the first load
   comes first there too. */
#if PF_OPS_SHUFFLES == PF_SHUFFLES_DIRECT
#  define PF_OPS_IN_ORDER(op, a, b, out0, out1) Ops::op(a, b, out0, out1)
#elif PF_OPS_SHUFFLES == PF_SHUFFLES_IN_ORDER
#  define PF_OPS_IN_ORDER(op, a, b, out0, out1)    \
    do {                                           \
      const typename Ops::Reg in_order_a = (a);    \
      const typename Ops::Reg in_order_b = (b);    \
      Ops::op(in_order_a, in_order_b, out0, out1); \
    } while (0)
#elif PF_OPS_SHUFFLES == PF_SHUFFLES_OUT_LAST
#  define PF_OPS_IN_ORDER(op, a, b, out0, out1)                \
    do {                                                       \
      const typename Ops::Reg in_order_a = (a);                \
      const typename Ops::Reg in_order_b = (b);                \
      typename Ops::Reg       out_last_0, out_last_1;          \
      Ops::op(in_order_a, in_order_b, out_last_0, out_last_1); \
      out0 = out_last_0;                                       \
      out1 = out_last_1;                                       \
    } while (0)
#else
#  error "PF_OPS_SHUFFLES has none of the three values"
#endif
#ifndef INTERLEAVE2
#  define INTERLEAVE2(a, b, lo, hi) PF_OPS_IN_ORDER(interleave2, a, b, lo, hi)
#endif
#ifndef UNINTERLEAVE2
#  define UNINTERLEAVE2(a, b, even, odd) PF_OPS_IN_ORDER(uninterleave2, a, b, even, odd)
#endif

#define VLOAD_TRANSPOSE8(p, st, r0, r1, r2, r3, r4, r5, r6, r7) \
  Ops::load_transpose8(p, st, r0, r1, r2, r3, r4, r5, r6, r7)
#define VSTORE_TRANSPOSE8(p, st, r0, r1, r2, r3, r4, r5, r6, r7) \
  Ops::store_transpose8(p, st, r0, r1, r2, r3, r4, r5, r6, r7)

#endif
