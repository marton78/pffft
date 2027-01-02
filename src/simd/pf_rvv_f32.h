// Copyright (c) 2026 Michael Neuling
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backends for float with the vector instructions of RISC-V (RVV 1.0): four lanes in a
vector of 128 bits, and eight lanes in one register of 256 bits.

`pf_rvv_impl.h` has the code for four lanes. This file has the code for eight lanes, the struct
`RvvF32x8`. `pf_ops.h` describes its functions and members. The comments here say only what is
special about RISC-V.

The macro `PF_OPS_EIGHT` is the name of the struct with eight lanes. The struct exists only in
64-bit code, and only if the target of the compiler promises registers of at least 256 bits. It also
needs GCC 14 or Clang 17, or a newer version. If `PFFFT_DISABLE_WIDE` is defined, the struct does
not exist. `make_setup()` in `src/fft/api.hpp` decides which transforms run with eight lanes.

**Segment instructions.** Shuffles between registers are slow on RISC-V, and the transpose of an 8x8
matrix needs 24 of them. But RISC-V has segment instructions, which move several registers at once
between the memory and the CPU, and shuffle at the same time. The struct uses two kinds:

- vlseg2e32 and vsseg2e32 load and store two registers whose lanes alternate in memory. That is a
  load and `uninterleave2()` in one instruction, or `interleave2()` and a store.
- vlsseg4e32 and vssseg4e32 have a stride. For each lane, they load or store four neighbouring
  floats, one for each of four registers. The next lane is `stride` bytes further. So a load gives
  four columns of a matrix, and two loads transpose an 8x8 matrix.

These instructions take less time than the shuffles (docs/tuning.md). So the functions that
transpose or interleave and access the memory use them. Only `load_pairs()` works in another way,
because that is even faster on the SpacemiT X60. The comment at `load_pairs()` says how.

There are two versions of these functions:

- For Clang, they use shuffles where Clang makes segment instructions of them, and intrinsics for
  the instructions with a stride.
- For GCC, they are inline assembly. GCC makes slow code of the shuffles, and of the intrinsics too.
  The comment at this version has the details.
*/

#ifndef PF_RVV_F32_H
#define PF_RVV_F32_H

#include "../pffft_config.h"
#include "pf_may_alias.h"

#if defined(__riscv_vector)
// the definitions that pf_rvv_impl.h needs
#  define PF_RVV_OPS    RvvF32x4
#  define PF_RVV_SCALAR float
#  define PF_RVV_SQRT   __builtin_sqrtf
#  include "pf_rvv_impl.h"  // IWYU pragma: export
#endif

#if defined(__riscv_vector) && __riscv_xlen == 64 && __riscv_v_min_vlen >= 256 && \
    !defined(PFFFT_DISABLE_WIDE) &&                                               \
    ((defined(__clang__) && __clang_major__ >= 17) || (!defined(__clang__) && __GNUC__ >= 14))
#  include <cstddef>  // ptrdiff_t
#  include <cstdint>  // uintptr_t
#  if defined(__clang__)
#    include <riscv_vector.h>
#  endif
namespace {
/// The operations for eight floats in one register.
struct RvvF32x8
{
  static constexpr int lanes = 8;

  using Scalar = float;

  // The vector is aligned like one lane. The attribute must stand at this place: after the type,
  // Clang ignores the alignment.
  using Vec __attribute__((vector_size(8 * sizeof(Scalar)), aligned(alignof(Scalar)))) = Scalar;
  static_assert(alignof(Vec) == alignof(Scalar), "the vector type has another alignment");
  using Reg = Vec;

  /// A vector and its lanes.
  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };

  // The arrays of a transform for float are aligned to 16 bytes. On the SpacemiT X60, vectors at
  // such addresses take no extra time, even if they cross the end of a cache line.
  static constexpr int buffer_align = 16;
  static constexpr int stack_align  = 16;

  static constexpr bool interleaved_access = true;  // store_interleaved(), load_interleaved()
  static constexpr bool real_transforms    = true;  // the functions for steps_real8.hpp

  // The comment at the top of `pf_ops.h` describes each of the functions below.

  static ALWAYS_INLINE(Vec) zero() { return set1(0); }
  static ALWAYS_INLINE(Vec) set1(Scalar s) { return Vec{s, s, s, s, s, s, s, s}; }
  static ALWAYS_INLINE(Vec) load(const Scalar* p) { return *reinterpret_cast<const Vec*>(p); }
  static ALWAYS_INLINE(Vec) loadu(const Scalar* p) { return *reinterpret_cast<const Vec*>(p); }

  static ALWAYS_INLINE(void) load_transpose8(const Vec* v, int st, Vec& r0, Vec& r1, Vec& r2,
                                             Vec& r3, Vec& r4, Vec& r5, Vec& r6, Vec& r7)
  {
    const Scalar*   p      = reinterpret_cast<const Scalar*>(v);
    const ptrdiff_t stride = st * ptrdiff_t(sizeof(Vec));
    load_columns(p, stride, r0, r1, r2, r3);
    load_columns(p + 4, stride, r4, r5, r6, r7);
  }
  // The last argument, in_order, has no effect: each instruction stores four columns at once.
  static ALWAYS_INLINE(void) store_transpose8(Vec* v, int st, Vec r0, Vec r1, Vec r2, Vec r3,
                                              Vec r4, Vec r5, Vec r6, Vec r7, bool = false)
  {
    Scalar*         p      = reinterpret_cast<Scalar*>(v);
    const ptrdiff_t stride = st * ptrdiff_t(sizeof(Vec));
    store_columns(p, stride, r0, r1, r2, r3);
    store_columns(p + 4, stride, r4, r5, r6, r7);
  }
  // The next two functions move a complex 8x8 matrix. A row in memory is 16 floats: 8 real parts,
  // then 8 imaginary parts. b.r0 to b.r7 are the columns of the real parts, b.i0 to b.i7 those of
  // the imaginary parts. Each call moves four columns: r0 to r3, r4 to r7, i0 to i3, i4 to i7. The
  // first number between < and > chooses the registers for GCC, see load_columns_in(). With From1,
  // v points to row 1, and row 0 is left out.
  template <bool From1, class Block> static ALWAYS_INLINE(void) load_block8(const Vec* v, Block& b)
  {
    constexpr ptrdiff_t stride = 2 * sizeof(Vec);
    const Scalar*       p      = reinterpret_cast<const Scalar*>(v);
    load_columns_in<0, From1>(p, stride, b.r0, b.r1, b.r2, b.r3);
    load_columns_in<1, From1>(p + 4, stride, b.r4, b.r5, b.r6, b.r7);
    load_columns_in<2, From1>(p + 8, stride, b.i0, b.i1, b.i2, b.i3);
    load_columns_in<3, From1>(p + 12, stride, b.i4, b.i5, b.i6, b.i7);
  }
  template <bool From1, class Block> static ALWAYS_INLINE(void) store_block8(Vec* v, const Block& b)
  {
    constexpr ptrdiff_t stride = 2 * sizeof(Vec);
    Scalar*             p      = reinterpret_cast<Scalar*>(v);
    store_columns_in<0, From1>(p, stride, b.r0, b.r1, b.r2, b.r3);
    store_columns_in<1, From1>(p + 4, stride, b.r4, b.r5, b.r6, b.r7);
    store_columns_in<2, From1>(p + 8, stride, b.i0, b.i1, b.i2, b.i3);
    store_columns_in<3, From1>(p + 12, stride, b.i4, b.i5, b.i6, b.i7);
  }

  // The instruction vfslide1down.vf moves each lane to the next lower one, and puts s into lane 7.
  static ALWAYS_INLINE(Vec) shift_in(Vec a, Scalar s)
  {
#  ifdef __clang__
    return to_vec(__riscv_vfslide1down_vf_f32m1(from_vec(a), s, lanes));
#  else
    Vec r;
    __asm__("vsetivli zero, 8, e32, m1, ta, ma\n\tvfslide1down.vf %0, %1, %2"
            : "=vr"(r)
            : "vr"(a), "f"(s)
            : "vl", "vtype");
    return r;
#  endif
  }

  // The next two functions copy the seven pairs to or from an array that has room for the eighth.
  template <int Group> static ALWAYS_INLINE(void) store_pairs_from1(Scalar* p, Vec a, Vec b)
  {
    alignas(2 * sizeof(Scalar)) Scalar pairs[16];
    store_pairs<Group, true>(pairs, a, b);
    for (int j = 0; j < 14; ++j) p[j] = pairs[j];
  }
  static ALWAYS_INLINE(void) load_pairs_from1(const Scalar* p, Vec& a, Vec& b)
  {
    alignas(2 * sizeof(Scalar)) Scalar pairs[16];
    for (int j = 0; j < 14; ++j) pairs[j] = p[j];
    pairs[14] = pairs[15] = 0;
    load_pairs<true>(pairs, a, b);
  }

  // ---- The functions with segment instructions ----

  /// The address of row 0, for the functions with `From1`. A segment instruction needs this address
  /// even if the mask leaves out row 0. Row 0 can be outside the array, and C++ does not allow to
  /// compute a pointer that is before an array. So the result is an integer.
  /// @param row1    the address of row 1
  /// @param stride  the distance of two rows in bytes
  /// @returns the address of row 0
  static ALWAYS_INLINE(uintptr_t) row0_address(const Scalar* row1, ptrdiff_t stride)
  {
    return reinterpret_cast<uintptr_t>(row1) - uintptr_t(stride);
  }

#  if defined(__clang__)
  // The version for Clang. Clang makes the segment instructions vlseg2e32 and vsseg2e32 of the
  // shuffles in the next two functions.

  /// Two vectors that are next to each other in memory.
  using Pair __attribute__((vector_size(16 * sizeof(Scalar)), aligned(alignof(Scalar)))) = Scalar;

  static ALWAYS_INLINE(void) store_interleaved(Vec* p, Vec a, Vec b)
  {
    *reinterpret_cast<Pair*>(p) =
        __builtin_shufflevector(a, b, 0, 8, 1, 9, 2, 10, 3, 11, 4, 12, 5, 13, 6, 14, 7, 15);
  }
  static ALWAYS_INLINE(void) load_interleaved(const Vec* p, Vec& even, Vec& odd)
  {
    const Pair x = *reinterpret_cast<const Pair*>(p);
    even         = __builtin_shufflevector(x, x, 0, 2, 4, 6, 8, 10, 12, 14);
    odd          = __builtin_shufflevector(x, x, 1, 3, 5, 7, 9, 11, 13, 15);
  }
  // Stores the pairs of scalars [a0 b0], [a1 b1], ... If Reversed, [a7 b7] comes first in memory.
  // This version does not use the parameter Group, which chooses registers for GCC.
  template <int Group, bool Reversed, bool Whole = false> static ALWAYS_INLINE(void)
  store_pairs(Scalar* p, Vec a, Vec b)
  {
    if (Reversed) store_interleaved(reinterpret_cast<Vec*>(p), reverse8(a), reverse8(b));
    else store_interleaved(reinterpret_cast<Vec*>(p), a, b);
  }
  // The inverse of store_pairs(). The function loads each pair of scalars as one integer of 64
  // bits. The lower half of the integer is a lane of a. A shift by 32 bits gives the upper half, a
  // lane of b. On the X60, this is faster than vlseg2e32, which load_interleaved() uses. The type
  // U64 is aligned to 4 bytes only, so Clang chooses instructions that accept such addresses.
  template <bool Reversed> static ALWAYS_INLINE(void) load_pairs(const Scalar* p, Vec& a, Vec& b)
  {
    using U64 PF_MAY_ALIAS __attribute__((vector_size(64), aligned(4))) = unsigned long;
    using U32 __attribute__((vector_size(32))) = unsigned;
    const U64 x = *reinterpret_cast<const U64*>(p);
    a = reinterpret_cast<Vec>(__builtin_convertvector(x, U32));
    b = reinterpret_cast<Vec>(__builtin_convertvector(x >> 32, U32));
    if (Reversed) a = reverse8(a), b = reverse8(b);
  }

private:
  /// Reverses the order of the lanes.
  /// @param a  the vector
  /// @returns  [a7 a6 a5 a4 a3 a2 a1 a0]
  static ALWAYS_INLINE(Vec) reverse8(Vec a)
  {
    return __builtin_shufflevector(a, a, 7, 6, 5, 4, 3, 2, 1, 0);
  }
  // Clang makes instructions with a stride only of intrinsics, and not of shuffles. It converts
  // between Vec and the type of the intrinsics only through memory. Even with these conversions,
  // the instructions with a stride are faster than shuffles. In the next two functions, the
  // variable in memory is aligned to 16 bytes. Vec needs only 4 bytes, but the X60 is slower if the
  // address is no multiple of 16.

  /// Converts a vector from the type of the intrinsics to `Vec`.
  /// @param x  the vector
  /// @returns  the same lanes as a `Vec`
  static ALWAYS_INLINE(Vec) to_vec(vfloat32m1_t x)
  {
    alignas(stack_align) Vec v;
    __riscv_vse32_v_f32m1(reinterpret_cast<Scalar*>(&v), x, lanes);
    return v;
  }
  /// Converts a vector from `Vec` to the type of the intrinsics.
  /// @param v  the vector
  /// @returns  the same lanes in the type of the intrinsics
  static ALWAYS_INLINE(vfloat32m1_t) from_vec(Vec v)
  {
    alignas(stack_align) const Vec x = v;
    return __riscv_vle32_v_f32m1(reinterpret_cast<const Scalar*>(&x), lanes);
  }
  /// Loads four neighbouring columns of a matrix with eight rows.
  /// @param p               the first element of the first column
  /// @param stride          the distance between two rows, in bytes
  /// @param c0, c1, c2, c3  the function writes the columns to these vectors
  static ALWAYS_INLINE(void) load_columns(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                          Vec& c2, Vec& c3)
  {
    const vfloat32m1x4_t c = __riscv_vlsseg4e32_v_f32m1x4(p, stride, lanes);
    c0                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 0));
    c1                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 1));
    c2                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 2));
    c3                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 3));
  }
  /// Stores four neighbouring columns of a matrix with eight rows, the inverse of `load_columns()`.
  /// @param p               the first element of the first column
  /// @param stride          the distance between two rows, in bytes
  /// @param c0, c1, c2, c3  the columns
  static ALWAYS_INLINE(void) store_columns(Scalar* p, ptrdiff_t stride, Vec c0, Vec c1, Vec c2,
                                           Vec c3)
  {
    const vfloat32m1x4_t c =
        __riscv_vcreate_v_f32m1x4(from_vec(c0), from_vec(c1), from_vec(c2), from_vec(c3));
    __riscv_vssseg4e32_v_f32m1x4(p, stride, c, lanes);
  }
  /// Makes the mask that leaves out row 0.
  /// @returns  a mask that is false for lane 0 and true for the lanes 1 to 7
  static ALWAYS_INLINE(vbool32_t) mask_from1()
  {
    return __riscv_vmsne_vx_u32m1_b32(__riscv_vid_v_u32m1(lanes), 0, lanes);
  }
  /// Loads four columns as `load_columns()`, for `load_block8()`.
  /// @tparam Group  0 to 3, chooses the registers for the columns. Only the version for GCC uses
  ///                the parameter.
  /// @tparam From1  If true, p points to row 1. The function does not read row 0, and sets lane 0 of
  ///                the columns to 0.
  /// @param p, stride, c0, c1, c2, c3  as in `load_columns()`
  template <int Group, bool From1>
  static ALWAYS_INLINE(void) load_columns_in(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                             Vec& c2, Vec& c3)
  {
    if (From1) {
      const vfloat32m1_t   zero = __riscv_vfmv_v_f_f32m1(0, lanes);
      const vfloat32m1x4_t c    = __riscv_vlsseg4e32_v_f32m1x4_mu(
          mask_from1(), __riscv_vcreate_v_f32m1x4(zero, zero, zero, zero),
          reinterpret_cast<const Scalar*>(row0_address(p, stride)), stride, lanes);
      c0 = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 0));
      c1 = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 1));
      c2 = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 2));
      c3 = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 3));
    } else load_columns(p, stride, c0, c1, c2, c3);
  }
  /// Stores four columns as `store_columns()`, for `store_block8()`.
  /// @tparam Group  0 to 3, chooses the registers for the columns. Only the version for GCC uses
  ///                the parameter.
  /// @tparam From1  If true, p points to row 1. The function does not write row 0, and ignores lane
  ///                0 of the columns.
  /// @param p, stride, c0, c1, c2, c3  as in `store_columns()`
  template <int Group, bool From1>
  static ALWAYS_INLINE(void) store_columns_in(Scalar* p, ptrdiff_t stride, Vec c0, Vec c1, Vec c2,
                                              Vec c3)
  {
    if (From1) {
      const vfloat32m1x4_t c =
          __riscv_vcreate_v_f32m1x4(from_vec(c0), from_vec(c1), from_vec(c2), from_vec(c3));
      __riscv_vssseg4e32_v_f32m1x4_m(
          mask_from1(), reinterpret_cast<Scalar*>(row0_address(p, stride)), stride, c, lanes);
    } else store_columns(p, stride, c0, c1, c2, c3);
  }
#  else
  // The version for GCC. GCC does not make segment instructions of shuffles. It uses vrgather, the
  // general shuffle.
  //
  // The registers of a segment instruction must be consecutive. With the intrinsics, GCC 14 and 15
  // first move the vectors into such registers one by one, and the real transforms take 5 to 17%
  // more time on the X60 than with inline assembly. So the functions are asm statements, and their
  // variables name the registers.

  /// The text of an asm statement: `instruction`, and before it a vsetivli. The vsetivli says that
  /// the instruction works on eight lanes of 32 bits (8, e32), and that each vector is one register
  /// (m1). This changes the registers `vl` and `vtype`, so each statement names them as changed.
#    define PF_RVV_ASM(instruction) "vsetivli zero, 8, e32, m1, ta, ma\n\t" instruction

  static ALWAYS_INLINE(void) store_interleaved(Vec* p, Vec a, Vec b)
  {
    store_pairs_0<false>(reinterpret_cast<Scalar*>(p), a, b);
  }
  static ALWAYS_INLINE(void) load_interleaved(const Vec* p, Vec& even, Vec& odd)
  {
    register Vec v8 __asm__("v8");
    register Vec v9 __asm__("v9");
    __asm__(PF_RVV_ASM("vlseg2e32.v v8, (%2)")
            : "=vr"(v8), "=vr"(v9)
            : "r"(p), "m"(*reinterpret_cast<const Vec(*)[2]>(p))
            : "vl", "vtype");
    even = v8;
    odd  = v9;
  }
  // Stores the pairs of scalars as in the version for Clang. Group, 0 to 7, chooses the two
  // registers of the store: v8 and v9, v10 and v11, up to v22 and v23. If the eight stores of a
  // matrix use different registers, GCC moves fewer vectors between registers.
  template <int Group, bool Reversed, bool Whole = false> static ALWAYS_INLINE(void)
  store_pairs(Scalar* p, Vec a, Vec b)
  {
    if (Group == 0) store_pairs_0<Reversed>(p, a, b);
    if (Group == 1) store_pairs_1<Reversed>(p, a, b);
    if (Group == 2) store_pairs_2<Reversed>(p, a, b);
    if (Group == 3) store_pairs_3<Reversed>(p, a, b);
    if (Group == 4) store_pairs_4<Reversed>(p, a, b);
    if (Group == 5) store_pairs_5<Reversed>(p, a, b);
    if (Group == 6) store_pairs_6<Reversed>(p, a, b);
    if (Group == 7) store_pairs_7<Reversed>(p, a, b);
  }
  // As in the version for Clang, the function loads each pair of scalars into 64 bits, and
  // separates the halves with two shifts (vnsrl). If Reversed, a load with a negative stride reads
  // the pairs from the last to the first, as elements of 64 bits. Such a load can fault if the
  // address of an element is no multiple of 8, so p must be aligned like a pair of scalars.
  template <bool Reversed> static ALWAYS_INLINE(void) load_pairs(const Scalar* p, Vec& a, Vec& b)
  {
    if (Reversed)
      __asm__("vsetivli zero, 8, e64, m2, ta, ma\n\tvlse64.v v24, (%2), %3\n\t"  //
              PF_RVV_ASM("vnsrl.wi %0, v24, 0\n\tvnsrl.wx %1, v24, %4")
              : "=&vr"(a), "=&vr"(b)
              : "r"(p + 14), "r"(ptrdiff_t(-8)), "r"(32), "m"(*reinterpret_cast<const Scalar(*)[16]>(p))
              : "vl", "vtype", "v24", "v25");
    else
      __asm__("vsetivli zero, 16, e32, m2, ta, ma\n\tvle32.v v24, (%2)\n\t"  //
              PF_RVV_ASM("vnsrl.wi %0, v24, 0\n\tvnsrl.wx %1, v24, %3")
              : "=&vr"(a), "=&vr"(b)
              : "r"(p), "r"(32), "m"(*reinterpret_cast<const Scalar(*)[16]>(p))
              : "vl", "vtype", "v24", "v25");
  }

private:
  /// Loads four neighbouring columns of a matrix with eight rows.
  /// @param p, stride, c0, c1, c2, c3  as in the version for Clang above
  static ALWAYS_INLINE(void) load_columns(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                          Vec& c2, Vec& c3)
  {
    load_columns_0<false>(p, stride, c0, c1, c2, c3);
  }
  /// Stores four neighbouring columns of a matrix with eight rows, the inverse of `load_columns()`.
  /// @param p, stride, c0, c1, c2, c3  as in the version for Clang above
  static ALWAYS_INLINE(void) store_columns(Scalar* p, ptrdiff_t stride, Vec c0, Vec c1, Vec c2,
                                           Vec c3)
  {
    store_columns_0<false>(p, stride, c0, c1, c2, c3);
  }

  /// Defines the functions `load_columns_0()` and `store_columns_0()`, and the same for 1, 2 and 3.
  /// They are `load_columns()` and `store_columns()` with fixed registers.
  ///
  /// - `group` is the number in the names, and a, b, c and d are the registers. `load_block8()` and
  ///   `store_block8()` use other registers for each of their four calls, because GCC then moves
  ///   fewer vectors between registers.
  /// - With `From1`, the functions leave out row 0. The mask in v0 is 254: one bit for each lane,
  ///   and only bit 0 is 0. The load has a vsetivli of its own, with the setting mu. With mu, lane
  ///   0 of the registers keeps its value 0. The ma of PF_RVV_ASM does not promise this.
  /// - The stores name all memory as changed ("memory"), and not only the memory that they write. A
  ///   loop moves one 8x8 matrix after the other. Without "memory", GCC mixes the instructions of
  ///   two matrices, and moves more vectors between registers.
#    define PF_RVV_COLUMNS(group, a, b, c, d)                                                     \
      template <bool From1>                                                                       \
      static ALWAYS_INLINE(void) load_columns_##group(const Scalar* p, ptrdiff_t stride, Vec& c0, \
                                                      Vec& c1, Vec& c2, Vec& c3)                  \
      {                                                                                           \
        if (From1) {                                                                              \
          register Vec x0 __asm__(#a) = zero();                                                   \
          register Vec x1 __asm__(#b) = x0;                                                       \
          register Vec x2 __asm__(#c) = x0;                                                       \
          register Vec x3 __asm__(#d) = x0;                                                       \
          __asm__("vsetivli zero, 8, e32, m1, ta, mu\n\tvmv.s.x v0, %6\n\t"                       \
                  "vlsseg4e32.v " #a ", (%4), %5, v0.t"                                           \
                  : "+vr"(x0), "+vr"(x1), "+vr"(x2), "+vr"(x3)                                    \
                  : "r"(row0_address(p, stride)), "r"(stride), "r"(254),                          \
                    "m"(*reinterpret_cast<const Scalar(*)[]>(p))                                  \
                  : "vl", "vtype", "v0");                                                         \
          c0 = x0, c1 = x1, c2 = x2, c3 = x3;                                                     \
        } else {                                                                                  \
          register Vec x0 __asm__(#a);                                                            \
          register Vec x1 __asm__(#b);                                                            \
          register Vec x2 __asm__(#c);                                                            \
          register Vec x3 __asm__(#d);                                                            \
          __asm__(PF_RVV_ASM("vlsseg4e32.v " #a ", (%4), %5")                                     \
                  : "=vr"(x0), "=vr"(x1), "=vr"(x2), "=vr"(x3)                                    \
                  : "r"(p), "r"(stride), "m"(*reinterpret_cast<const Scalar(*)[]>(p))             \
                  : "vl", "vtype");                                                               \
          c0 = x0, c1 = x1, c2 = x2, c3 = x3;                                                     \
        }                                                                                         \
      }                                                                                           \
      template <bool From1>                                                                       \
      static ALWAYS_INLINE(void) store_columns_##group(Scalar* p, ptrdiff_t stride, Vec c0,       \
                                                       Vec c1, Vec c2, Vec c3)                    \
      {                                                                                           \
        register Vec x0 __asm__(#a) = c0;                                                         \
        register Vec x1 __asm__(#b) = c1;                                                         \
        register Vec x2 __asm__(#c) = c2;                                                         \
        register Vec x3 __asm__(#d) = c3;                                                         \
        if (From1)                                                                                \
          __asm__(PF_RVV_ASM("vmv.s.x v0, %2\n\tvssseg4e32.v " #a ", (%0), %1, v0.t")             \
                  :                                                                               \
                  : "r"(row0_address(p, stride)), "r"(stride), "r"(254), "vr"(x0), "vr"(x1),      \
                    "vr"(x2), "vr"(x3)                                                            \
                  : "vl", "vtype", "v0", "memory");                                               \
        else                                                                                      \
          __asm__(PF_RVV_ASM("vssseg4e32.v " #a ", (%0), %1")                                     \
                  :                                                                               \
                  : "r"(p), "r"(stride), "vr"(x0), "vr"(x1), "vr"(x2), "vr"(x3)                   \
                  : "vl", "vtype", "memory");                                                     \
      }

  /// The functions for the four values of `Group`, see `load_columns_in()` and
  /// `store_columns_in()`.
  /// @param p, stride, c0, c1, c2, c3  as in `load_columns()` and `store_columns()`
  PF_RVV_COLUMNS(0, v8, v9, v10, v11)
  PF_RVV_COLUMNS(1, v12, v13, v14, v15)
  PF_RVV_COLUMNS(2, v16, v17, v18, v19)
  PF_RVV_COLUMNS(3, v20, v21, v22, v23)
#    undef PF_RVV_COLUMNS

  /// Defines the function `store_pairs_0()`, and the same for 1 to 7. They are `store_pairs()` with
  /// fixed registers: `group` is the number in the name, and a and b are the registers. These
  /// stores name only the 16 floats that they write as changed.
#    define PF_RVV_PAIRS(group, a, b)                                           \
      template <bool Reversed>                                                  \
      static ALWAYS_INLINE(void) store_pairs_##group(Scalar* p, Vec re, Vec im) \
      {                                                                         \
        register Vec x0 __asm__(#a) = re;                                       \
        register Vec x1 __asm__(#b) = im;                                       \
        if (Reversed)                                                           \
          __asm__(PF_RVV_ASM("vssseg2e32.v " #a ", (%1), %2")                   \
                  : "=m"(*reinterpret_cast<Scalar(*)[16]>(p))                   \
                  : "r"(p + 14), "r"(ptrdiff_t(-8)), "vr"(x0), "vr"(x1)        \
                  : "vl", "vtype");                                             \
        else                                                                    \
          __asm__(PF_RVV_ASM("vsseg2e32.v " #a ", (%1)")                        \
                  : "=m"(*reinterpret_cast<Scalar(*)[16]>(p))                   \
                  : "r"(p), "vr"(x0), "vr"(x1)                                  \
                  : "vl", "vtype");                                             \
      }

  PF_RVV_PAIRS(0, v8, v9)
  PF_RVV_PAIRS(1, v10, v11)
  PF_RVV_PAIRS(2, v12, v13)
  PF_RVV_PAIRS(3, v14, v15)
  PF_RVV_PAIRS(4, v16, v17)
  PF_RVV_PAIRS(5, v18, v19)
  PF_RVV_PAIRS(6, v20, v21)
  PF_RVV_PAIRS(7, v22, v23)
#    undef PF_RVV_PAIRS

  /// Loads four columns as `load_columns()`, for `load_block8()`.
  /// @tparam Group  0 to 3, chooses the registers for the columns
  /// @tparam From1  If true, p points to row 1. The function does not read row 0, and sets lane 0 of
  ///                the columns to 0.
  /// @param p, stride, c0, c1, c2, c3  as in `load_columns()`
  template <int Group, bool From1>
  static ALWAYS_INLINE(void) load_columns_in(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                             Vec& c2, Vec& c3)
  {
    if (Group == 0) load_columns_0<From1>(p, stride, c0, c1, c2, c3);
    else if (Group == 1) load_columns_1<From1>(p, stride, c0, c1, c2, c3);
    else if (Group == 2) load_columns_2<From1>(p, stride, c0, c1, c2, c3);
    else if (Group == 3) load_columns_3<From1>(p, stride, c0, c1, c2, c3);
  }
  /// Stores four columns as `store_columns()`, for `store_block8()`.
  /// @tparam Group  0 to 3, chooses the registers for the columns
  /// @tparam From1  If true, p points to row 1. The function does not write row 0, and ignores lane
  ///                0 of the columns.
  /// @param p, stride, c0, c1, c2, c3  as in `store_columns()`
  template <int Group, bool From1>
  static ALWAYS_INLINE(void) store_columns_in(Scalar* p, ptrdiff_t stride, Vec c0, Vec c1, Vec c2,
                                              Vec c3)
  {
    if (Group == 0) store_columns_0<From1>(p, stride, c0, c1, c2, c3);
    else if (Group == 1) store_columns_1<From1>(p, stride, c0, c1, c2, c3);
    else if (Group == 2) store_columns_2<From1>(p, stride, c0, c1, c2, c3);
    else if (Group == 3) store_columns_3<From1>(p, stride, c0, c1, c2, c3);
  }
#    undef PF_RVV_ASM
#  endif
};
}  // namespace
#  define PF_OPS_EIGHT RvvF32x8
#endif

#endif  // PF_RVV_F32_H
