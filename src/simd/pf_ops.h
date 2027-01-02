// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// SPDX-License-Identifier: NCL

/**
@file
@brief What the struct of a SIMD backend must have, and the macros by which pffft calls its
functions.

A SIMD backend has the vector operations of one instruction set, for float or for double. Its header
in `src/simd/` defines a struct with these operations. The name of the struct says the instruction
set, the scalar and the number of lanes: `AvxF64x4` is AVX, double, four lanes. The header also
defines the macro `PF_OPS` as the name of its struct.

This file has two parts:

- This comment describes all members and functions of such a struct that other code uses. The
  comments in the backends do not repeat the descriptions. They say only what is special about a
  backend.
- The macros below, such as `VADD(a, b)`, call the functions of the struct. The code of the
  transforms uses mostly these macros.

`pf_f32.h` (float) and `pf_f64.h` (double) choose the backend. They include this file after the
header of the backend, because the macros depend on macros of the backend. Code that uses the
operations includes one of these two headers, and not this file. docs/glossary.md explains the
terms, such as lane, layout and wide register.

Three headers define a struct with eight lanes, and `PF_OPS_EIGHT` as its name: `pf_avx_f32.h`,
`pf_avx512_f64.h` and `pf_rvv_f32.h`. The code then has two structs: `PF_OPS_EIGHT`, and `PF_OPS`
with four lanes.

All structs are in an unnamed namespace. A library can contain several copies of the code, compiled
for different instruction sets. So each copy has its own struct.

## Rules for all functions

- The functions are static and always inlined.
- The functions take vectors by value. With Clang for RISC-V, those of the scalar backend take them
  by const reference, and `pf_scalar_impl.h` says why. A function with one result returns it. A
  function with several results writes them to references.
- A result can be written to the variable of an input, as in `interleave2(a, b, a, b)`.
  `load_transpose8()` and `gather_transpose8()` are different, because they read memory: their
  results must not be in the memory that they read.
- In some backends, `interleave2()` and `uninterleave2()` take their inputs by const reference.
  There, a vector is two registers, or the shuffle goes through memory. The function then chooses
  the order in which it loads the halves of the inputs. It writes a result only after it has read
  both inputs.
- `set1()` takes the scalar by value, or by const reference if the backend loads the scalar into all
  lanes with one instruction. The backend has the form for which its compilers make the best code.

A backend can have more functions for its own use. They have comments in the backend.

Some comments in `src/simd/` say that a loop is longer or shorter. They count the instructions that
the compiler makes for the loop.

## Types and constants

- `Scalar` is float or double.
- `Vec` is the type of a vector in memory. If a pointer or a reference points to a vector in an
  array of a transform, its type must use `Vec`. (Some functions below take a pointer to a scalar
  instead. The backend converts it.) The alignment of `Vec` is at most `buffer_align`. A template of
  the layout takes the type from the layout, as `L::Vec`, and never deduces it from an argument.
  `src/fft/layout.hpp` says why.
- `Reg` is the type of a local variable that holds a vector. `Reg` and `Vec` are the same vector
  type, but their alignment can be different. In most backends, `Reg` is `Vec`. In the float
  backends for NEON on 64-bit Arm and for WebAssembly, `Reg` is the type of the compiler, and its
  alignment is larger than that of `Vec`.
- `Union` is a union of a vector `v` and its lanes `f[lanes]`, for access to single lanes: `f[k]` is
  lane k. The code writes one member and reads the other. The C++ standard does not define this, but
  GCC and Clang do.
- `lanes` is the number of lanes. The header of the backend has the same number in the macro
  `SIMD_SZ`, for the preprocessor.
- `buffer_align` is the alignment, in bytes, that the input, the output and the work array of a
  transform must have. It is a multiple of the alignments of `Vec` and `Union` (`src/fft/layout.hpp`
  checks this).
- `stack_align` is the alignment, in bytes, of an array of `Vec` on the stack. It is the alignment
  of `Vec`, or more if `Vec` is aligned less than the registers. It is more with AVX (for double
  only in a variant), with AVX-512, with eight lanes on RISC-V, and for float with NEON on 64-bit
  Arm and with WebAssembly.

If `Vec` and `Reg` have different alignments, it is a mistake to use one for the other:

- `Reg` instead of `Vec`, for a pointer or a reference into an array of a transform. This is
  undefined behaviour. If the wrong pointer is an argument of a function, Clang reports an error in
  most cases (`-Werror=align-mismatch`). If it is the first value of a variable, Clang reports
  nothing. The alignment sanitizer finds the mistake when it runs `test_pffft_align16`.
- `Vec` instead of `Reg`, for a local variable. The results are correct, but a loop can be slower,
  because GCC then copies values between registers. No test finds this mistake.

Some constants are optional. If a backend does not have one, `src/fft/layout.hpp` takes the value
that stands here in parentheses.

- `interleaved_access` (false): true if the backend has `store_interleaved()` and
  `load_interleaved()`.
- `real_transforms` (false): only for a struct with eight lanes. Every such struct can run complex
  transforms. This constant is true if the struct can also run real transforms. Then it has the
  functions for `steps_real8.hpp` below. (A struct with four lanes always runs both kinds, and does
  not have the constant.)
- `split_transforms` (false): only for a struct with eight lanes. This constant is true if long
  complex transforms with eight lanes are split (`src/fft/split.hpp`). Then the struct has
  `gather_transpose8()`. (A struct with four lanes always splits, and does not have the constant.)
- `split_radix8` (false): true if split complex transforms can begin with passes of radix 8
  (`src/fft/split.hpp`). Such a pass needs many registers and FMA instructions.
- `pair_access` (`PairAccess::none`): says where the transforms use the functions for pairs of
  scalars below. `pf_ops_settings.h` has the values.
- `whole_lines` (true): false if the passes must never store whole cache lines with this backend,
  whatever the thresholds say.
- `zreorder_by_scalars` (false): true if `pffft_zreorder()` moves single scalars instead of vectors.

## Functions of every backend

In these lists, a, b, c and v are vectors, s is a scalar, and p is a pointer. [a0 a1 a2 a3] are the
lanes of a. Lane 0 is at the lowest address in memory.

    zero(), set1(s)          0 in all lanes, s in all lanes
    add(a, b)                a + b
    sub(a, b)                a - b
    mul(a, b)                a * b
    madd(a, b, c)            a*b + c
    nmadd(a, b, c)           c - a*b
    load(p)                  the vector at p. p points to a scalar, and is aligned to buffer_align.
    loadu(p)                 the same, but p needs only the alignment of a scalar

Some backends do not have all the functions for arithmetic, or have them for half a vector:
`half_set1`, `half_add`, `half_sub`, `half_mul`, `half_madd` and `half_nmadd`. The macros hide this
difference. See `PF_OPS_ARITHMETIC` below.

The functions `madd()` and `nmadd()` round their result either once, or twice: the product first,
then the sum. This depends on the backend. The same holds for the macros `VMADD` and `VNMADD`.

- Once, if the backend calls an FMA instruction by its intrinsic: x86 with FMA, 64-bit Arm, 32-bit
  Arm with VFPv4, Helium, AltiVec. `tests/test_fused_rounding.c` tests this.
- Twice, if there is no FMA instruction: x86 without FMA, 32-bit Arm without VFPv4, WebAssembly.
- Once or twice, with the relaxed SIMD of WebAssembly. The program that runs the WebAssembly code,
  such as a browser, chooses.
- Once or twice, if the backend writes the expression a*b + c: the scalar and the RISC-V backends.
  The compiler chooses, by the target and the option `-ffp-contract`.

## Functions of backends with four or eight lanes

The results are shown for four lanes. With eight lanes, the pattern is the same. The lower half of a
vector is the first half of its lanes. If a function has two results lo and hi, lo is the vector
that comes first in memory.

    swap_hl(a, b)            [b0 b1 a2 a3], the lower half of b and the upper half of a. The letters
                             h and l stand for high and low.
    interleave2(a, b, lo, hi)
                             lo = [a0 b0 a1 b1], hi = [a2 b2 a3 b3]
    uninterleave2(a, b, even, odd)
                             even = [a0 a2 b0 b2], odd = [a1 a3 b1 b3], the inverse of interleave2

A backend with `interleaved_access` does not need these three.

Only with four lanes:

    transpose4(r0, r1, r2, r3)
                             transposes the 4x4 matrix with these rows, in place
    set_lane0(a, s)          [s a1 a2 a3]
    reverse(a)               [a3 a2 a1 a0]
    reverse_pairs(a)         [a2 a3 a0 a1]

Only for float with four lanes. The mixers in `src/dsp/pf_mixer.cpp` use them:

    div(a, b), sqrt(a)       a / b, the square root of a
    storeu(p, v)             stores v to the lanes at p, which needs only the alignment of a scalar

Only with eight lanes:

    load_transpose8(p, st, r0, r1, ..., r7)
                             The 8 vectors at p, p + st, ..., p + 7*st are the rows of a matrix. The
                             function writes its columns to r0, ..., r7. p points to a Vec, and st
                             counts vectors.
    gather_transpose8(row, part, r0, r1, ..., r7)
                             the same for rows that are anywhere in memory: row j is the vector
                             row[j][part]. Only with split_transforms.
    store_transpose8(p, st, r0, r1, ..., r7, in_order)
                             the inverse of load_transpose8(). in_order is for float with AVX2 only:
                             if it is true, GCC does not move the stores of the function. Then the
                             two halves of each vector are stored one directly after the other.
                             pf_avx_f32.h says why. The default is false. The other backends ignore
                             in_order.

## Functions for prefetches

    prefetch(p)              prefetches the cache line at p. p can point outside of all arrays.

A backend has this function only if the passes gain from prefetches of their output. So far, these
are backends for x86 (`src/fft/passes/pass_policy.hpp`).

## Functions for interleaved complex numbers in memory

Only with `interleaved_access`, that is, for RISC-V with eight lanes. The backend has instructions
that load or store and shuffle at the same time. p points to a `Vec`.

    store_interleaved(p, a, b)
                             like interleave2(a, b, lo, hi), but stores lo to p[0] and hi to p[1]
    load_interleaved(p, even, odd)
                             like uninterleave2(p[0], p[1], even, odd)

## Functions for pairs of scalars, four lanes

Only with `pair_access`, that is, for double with AVX. `src/fft/steps/pair_access.hpp` uses them to
load and store the complex numbers of a spectrum one by one. A pair of scalars is half a vector. p
and q point to scalars, and are aligned to the size of a pair.

    pairs(a, b, lo, hi)      lo = [a0 b0 a2 b2], hi = [a1 b1 a3 b3]. The function is its own
                             inverse: pairs(lo, hi, a, b) gives a and b again.
    store_pair_lo(p, v)      stores [v0 v1] to p
    store_pair_hi(p, v)      stores [v2 v3] to p
    load_pairs(p, q)         [p[0] p[1] q[0] q[1]]

## Functions for real transforms with eight lanes

Only with `real_transforms`, that is, for float with AVX2 and FMA, and for float on RISC-V with
256-bit registers. `src/fft/steps/steps_real8.hpp` uses them. The template parameter From1 means
"from row 1 on".

    load_block8<From1>(p, b)
                             loads and transposes a complex 8x8 matrix. Row k is the vector of real
                             parts p[2*k] and the vector of imaginary parts p[2*k + 1]. Column j
                             goes to the members b.rj (real) and b.ij (imaginary) of the struct b.
                             With From1, p points to row 1, because row 0 can be outside the array.
                             The function does not read row 0, and sets lane 0 of all results to 0.
    store_block8<From1>(p, b)
                             the inverse. With From1, p points to row 1, and the function does not
                             write row 0.
    store_pairs<Group, Reversed, Whole>(p, a, b)
                             stores the 8 pairs of scalars [a0 b0], [a1 b1], ... to p, which points
                             to a scalar. If Reversed, the first pair in memory is [a7 b7]. p must
                             be aligned to 8 bytes, the size of a pair. Group, 0 to 7, does not
                             change the result. It says in which registers GCC puts a and b. A
                             caller with several stores in a row gives each store another number,
                             because GCC then moves fewer vectors between registers. Whole, false by
                             default, is a hint: true in a loop that only moves numbers. Then the
                             backend can choose stores of whole vectors.
    load_pairs<Reversed>(p, a, b)
                             the inverse. There is no Group, because the results can be in any
                             registers. This is not the load_pairs(p, q) of the section above.
    store_pairs_from1<Group>(p, a, b)
                             like store_pairs<Group, true>(p, a, b), but without the pair
                             [a0 b0]. So it stores 14 scalars.
    load_pairs_from1(p, a, b)
                             like load_pairs<true>(p, a, b), but loads only 14 scalars. a0 and b0
                             are 0.
    shift_in(a, s)           [a1 a2 a3 a4 a5 a6 a7 s]

## The struct Wide

If the struct of a backend has a member struct `Wide`, the passes also have wide kernels, in which
one 256-bit register holds two vectors of four lanes (`L::has_wide`, see
`src/fft/passes/butterflies.hpp`). Only float with SSE has it, if the compiler may use AVX2 and FMA.
In this list, [lo | hi] is such a register: the vector lo is in its lower half, the vector hi in its
upper half.

    Vec, Index               the type of such a register, and the type of the indices for permute
    add, sub, mul(a, b)      a + b, a - b, a * b
    madd(a, b, c)            a*b + c, rounded once
    msub(a, b, c)            a*b - c, rounded once
    nmadd(a, b, c)           c - a*b, rounded once
    load1(p), set1(s)        the scalar at p in all lanes, s in all lanes
    load(p), store(p, v)     loads or stores two vectors that are next to each other at p. p needs
                             only the alignment of a scalar.
    load2(lo, hi)            [*lo | *hi], for vectors at two places in memory
    store2(lo, hi, v)        the inverse
    lohi(a, b)               [lower half of a | upper half of b]
    hilo(a, b)               [upper half of a | lower half of b]
    swap(a)                  [upper half of a | lower half of a]
    interleave_index()       the indices with which permute() interleaves the two halves of v
    permute(v, interleave_index())
                             [lo | hi] of interleave2(re, im, lo, hi), if v is [re | im]
    prefetchw(p)             prefetches the cache line at p for writing
    l1_way_bytes             the size of one way of the L1 data cache in bytes, on Zen 3 and Zen 4
                             (AMD) and on Skylake (Intel). If the output streams of a pass are a
                             multiple of this size apart, the pass uses prefetchw()
                             (src/fft/passes/radix_complex_8_6.hpp).
*/

#ifndef PF_OPS_H
#define PF_OPS_H

#include "../pffft_config.h"
#include "pf_ops_settings.h"  // IWYU pragma: export

#include <cstdint>

#ifndef PF_OPS_ARITHMETIC
#  define PF_OPS_ARITHMETIC PF_ARITHMETIC_CALLS
#endif

// ---- The macros ----

/*
The macros take the struct from the type `Ops` in scope. Most kernels are functions of a class
template with the layout `L` as a parameter. Such a class has a member type `Ops`, which is
`L::Ops`. Code without a layout defines `Ops` itself, as `src/dsp/pf_mixer.cpp` does with `using Ops
= PF_OPS`. No header defines `Ops` outside a class. So if the definition is missing, the code does
not compile, instead of using the wrong struct.

**Why macros.** The code of the transforms is the same for all backends, but an addition is not:

- With one lane and on RISC-V, an addition is the operator +. The compiler fuses a product and a sum
  only if both are in one expression. With functions, each would be in an expression of its own, and
  the results would have other bits.
- If a vector is two registers, an addition is two operations in one expression. And if there is no
  FMA instruction, it matters whether the program computes a*b or c first. In both cases, functions
  for whole vectors make some loops longer.

So the code writes `VADD(a, b)`, and `PF_OPS_ARITHMETIC` says what the macro becomes.
`PF_OPS_ARITHMETIC` is a macro, and not a constant in the struct. The preprocessor cannot read a
constant of a struct. So `VADD` would have to call a function that reads the constant, and the
reasons above are against functions.

**PF_OPS_ARITHMETIC** says how the macros for arithmetic (VZERO, LD_PS1, VADD, VSUB, VMUL, VDIV,
VMADD, VNMADD) use the struct. The header of the backend defines it. Each backend has the value that
keeps the results and gives the shortest loops.

- `PF_ARITHMETIC_CALLS`, the default: the macros call the functions `add()`, `madd()` and so on.
- `PF_ARITHMETIC_NO_MADD`, for backends without FMA: the macros call the functions, but the struct
  has no `madd()` and no `nmadd()`. VMADD and VNMADD are an `add()` or a `sub()` of a `mul()`. The
  reason is the order of the operations. The arguments of a function are computed before its body.
  So `madd(a, b, c)` would compute c before a*b, and c is often a product or a load itself. Clang
  keeps this order, and with SSE some loops of radix 5 become longer.
- `PF_ARITHMETIC_HALVES`, for a `Vec` of two registers, `{lo, hi}`: the struct has `half_set1()`,
  `half_add()`, `half_sub()`, `half_mul()`, `half_madd()` and `half_nmadd()` for one register,
  instead of `zero()`, `set1()`, `add()`, `sub()`, `mul()`, `madd()` and `nmadd()`. Each macro makes
  a vector from two calls. So the program computes an expression of several operations for lo first,
  then for hi, and stores the result half by half. With functions for whole vectors, GCC computes
  the addresses of the arrays differently in the kernels of real transforms, and some of their loops
  become longer. These macros write their arguments twice, so the arguments must not have side
  effects. There is no VDIV.
- `PF_ARITHMETIC_OPERATORS`, for a `Vec` with the operators + - * / of the compiler: the macros are
  expressions with these operators, for any number of lanes. Only `zero()` and `set1()` are
  functions. The compiler decides which products it fuses with a sum, and this depends on the
  expression. So functions would give other results.

If the code has two structs, with four and with eight lanes, the macros are the same for both. So
the value must suit both. A struct with eight lanes needs `PF_ARITHMETIC_CALLS` or
`PF_ARITHMETIC_OPERATORS`.

**Macros of a backend.** For `interleave2()`, `uninterleave2()` and `transpose4()`, a call of a
function can make a loop longer. Then the backend has no such function, and defines the macro
INTERLEAVE2, UNINTERLEAVE2 or VTRANSPOSE4 itself.
*/

/// The macros for arithmetic. VZERO() is a vector of zeros, and LD_PS1(s) is a vector with the
/// scalar s in all lanes. VMADD(a, b, c) is a*b + c. VNMADD(a, b, c) is c - a*b, as fnmadd of x86.
/// The fnmadd of 64-bit Arm, RISC-V and PowerPC is another operation: -(a*b) - c.
#if PF_OPS_ARITHMETIC == PF_ARITHMETIC_HALVES
#  define PF_OPS_PAIR(lo, hi) (typename Ops::Vec{lo, hi})
#  define VZERO()             PF_OPS_PAIR(Ops::half_set1(0), Ops::half_set1(0))
#  define LD_PS1(s)           PF_OPS_PAIR(Ops::half_set1(s), Ops::half_set1(s))
#  define VADD(a, b) PF_OPS_PAIR(Ops::half_add((a).lo, (b).lo), Ops::half_add((a).hi, (b).hi))
#  define VSUB(a, b) PF_OPS_PAIR(Ops::half_sub((a).lo, (b).lo), Ops::half_sub((a).hi, (b).hi))
#  define VMUL(a, b) PF_OPS_PAIR(Ops::half_mul((a).lo, (b).lo), Ops::half_mul((a).hi, (b).hi))

#  define VMADD(a, b, c) \
    PF_OPS_PAIR(Ops::half_madd((a).lo, (b).lo, (c).lo), Ops::half_madd((a).hi, (b).hi, (c).hi))

#  define VNMADD(a, b, c) \
    PF_OPS_PAIR(Ops::half_nmadd((a).lo, (b).lo, (c).lo), Ops::half_nmadd((a).hi, (b).hi, (c).hi))
#else
#  define VZERO()   Ops::zero()
#  define LD_PS1(s) Ops::set1(s)
#  if PF_OPS_ARITHMETIC == PF_ARITHMETIC_OPERATORS
#    define VADD(a, b)      ((a) + (b))
#    define VSUB(a, b)      ((a) - (b))
#    define VMUL(a, b)      ((a) * (b))
#    define VDIV(a, b)      ((a) / (b))
#    define VMADD(a, b, c)  ((a) * (b) + (c))
#    define VNMADD(a, b, c) ((c) - (a) * (b))
#  else
#    define VADD(a, b) Ops::add(a, b)
#    define VSUB(a, b) Ops::sub(a, b)
#    define VMUL(a, b) Ops::mul(a, b)
#    define VDIV(a, b) Ops::div(a, b)
#    if PF_OPS_ARITHMETIC == PF_ARITHMETIC_CALLS
#      define VMADD(a, b, c)  Ops::madd(a, b, c)
#      define VNMADD(a, b, c) Ops::nmadd(a, b, c)
#    elif PF_OPS_ARITHMETIC == PF_ARITHMETIC_NO_MADD
#      define VMADD(a, b, c)  Ops::add(Ops::mul(a, b), c)
#      define VNMADD(a, b, c) Ops::sub(c, Ops::mul(a, b))
#    else
#      error "PF_OPS_ARITHMETIC has none of the four values"
#    endif
#  endif
#endif

/// A scalar f times a vector v: f*v, f*v + c and c - f*v.
#define SVMUL(f, v)      VMUL(LD_PS1(f), v)
#define SVMADD(f, v, c)  VMADD(LD_PS1(f), v, c)
#define SVNMADD(f, v, c) VNMADD(LD_PS1(f), v, c)

/// VCPLXMUL computes the complex products a *= b, one in each lane, and VCPLXMULCONJ computes a *=
/// conj(b). ar and br are vectors of real parts, ai and bi of imaginary parts. The macros overwrite
/// ar and ai. So the expressions br and bi must not contain ar or ai.
///
/// These are macros, because functions make some loops of the passes longer, with GCC for 64-bit
/// Arm and with Clang for SSE2, both for double.
#define VCPLXMUL(ar, ai, br, bi)               \
  do {                                         \
    const typename Ops::Reg t_ = VMUL(ar, bi); \
    ar = VNMADD(ai, bi, VMUL(ar, br));         \
    ai = VMADD(ai, br, t_);                    \
  } while (0)

#define VCPLXMULCONJ(ar, ai, br, bi)           \
  do {                                         \
    const typename Ops::Reg t_ = VMUL(ai, bi); \
    ai = VNMADD(ar, bi, VMUL(ai, br));         \
    ar = VMADD(ar, br, t_);                    \
  } while (0)

namespace {
/// Says whether an array at `p` has the alignment that the transforms need.
/// @tparam OpsT  the struct of the backend
/// @param p      the address
/// @returns true if `p` is a multiple of `OpsT::buffer_align`
template <class OpsT> ALWAYS_INLINE(bool) is_aligned(const void* p)
{
  return reinterpret_cast<uintptr_t>(p) % OpsT::buffer_align == 0;
}
}  // namespace

/// `is_aligned()` for the backend in scope.
#define VALIGNED(p) is_aligned<Ops>(p)

/// The functions with one result, for the backend in scope. Two names are special: S in VREV_S is
/// for scalars, C in VREV_C for complex numbers. VREV_S(a) is [a3 a2 a1 a0], and VREV_C(a) is [a2
/// a3 a0 a1].
#define VLOAD_ALIGNED(p)       Ops::load(p)
#define VLOAD_UNALIGNED(p)     Ops::loadu(p)
#define VSWAPHL(a, b)          Ops::swap_hl(a, b)
#define VSET_LANE0(a, s)       Ops::set_lane0(a, s)
#define VREV_S(a)              Ops::reverse(a)
#define VREV_C(a)              Ops::reverse_pairs(a)
#define VSTORE_UNALIGNED(p, v) Ops::storeu(p, v)
#define VSQRT(a)               Ops::sqrt(a)

// The functions with several results, for a backend that does not define these macros itself.
#ifndef VTRANSPOSE4
/// Transposes the 4x4 matrix with the rows r0, r1, r2 and r3, in place.
///
/// The macro copies the rows to local variables, and calls the function with these. If the rows are
/// elements of an array, and the function gets references to them, GCC keeps more of the array on
/// the stack.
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

#ifndef INTERLEAVE2
/// lo = [a0 b0 a1 b1], hi = [a2 b2 a3 b3], and the same pattern with eight lanes.
#  define INTERLEAVE2(a, b, lo, hi) Ops::interleave2(a, b, lo, hi)
#endif

#ifndef UNINTERLEAVE2
/// The inverse of INTERLEAVE2: even = [a0 a2 b0 b2], odd = [a1 a3 b1 b3].
#  define UNINTERLEAVE2(a, b, even, odd) Ops::uninterleave2(a, b, even, odd)
#endif

/// INTERLEAVE2_AT is INTERLEAVE2 with the results v[i] and v[i + 1]. UNINTERLEAVE2_AT is
/// UNINTERLEAVE2 with the inputs v[i] and v[i + 1]. If the backend has `store_interleaved()` and
/// `load_interleaved()`, the macros use these functions.
///
/// The macros also need the layout `L` in scope (`src/fft/layout.hpp`). They are macros, because
/// functions would also change the machine code of the backends that do not have
/// `store_interleaved()`.
#define INTERLEAVE2_AT(a, b, v, i)                                                  \
  do {                                                                              \
    if constexpr (L::interleaved_access) Ops::store_interleaved(&(v)[i], a, b);     \
    else INTERLEAVE2(a, b, (v)[i], (v)[(i) + 1]);                                   \
  } while (0)

#define UNINTERLEAVE2_AT(v, i, even, odd)                                           \
  do {                                                                              \
    if constexpr (L::interleaved_access) Ops::load_interleaved(&(v)[i], even, odd); \
    else UNINTERLEAVE2((v)[i], (v)[(i) + 1], even, odd);                            \
  } while (0)

/// The 8x8 transposes from and to memory, for eight lanes. VSTORE_TRANSPOSE8_IN_ORDER is
/// VSTORE_TRANSPOSE8 with stores in the order of the source code.
#define VLOAD_TRANSPOSE8(p, st, r0, r1, r2, r3, r4, r5, r6, r7) \
  Ops::load_transpose8(p, st, r0, r1, r2, r3, r4, r5, r6, r7)

#define VSTORE_TRANSPOSE8(p, st, r0, r1, r2, r3, r4, r5, r6, r7) \
  Ops::store_transpose8(p, st, r0, r1, r2, r3, r4, r5, r6, r7)

#define VSTORE_TRANSPOSE8_IN_ORDER(p, st, r0, r1, r2, r3, r4, r5, r6, r7) \
  Ops::store_transpose8(p, st, r0, r1, r2, r3, r4, r5, r6, r7, true)

#endif
