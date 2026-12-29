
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

#ifndef PF_RVV_F32_H
#define PF_RVV_F32_H

#include "../pffft_config.h"
#include "pf_may_alias.h"

/*
  RISC-V Vector (RVV 1.0), single precision (pf_rvv_impl.h).

  The backend has four lanes: vectors of 128 bits with a fixed length, made
  with GCC's vector_size attribute. The compiler translates the operations into
  RVV instructions (vfadd.vv, vfmul.vv, vfmadd.vv, ...). The compiler also chooses
  how many registers form a group (LMUL) and how many instructions an operation
  takes, by the smallest VLEN that its target promises.
*/
#if defined(__riscv_vector)
#  define PF_RVV_OPS    RvvF32x4
#  define PF_RVV_SCALAR float
#  define PF_RVV_SQRT   __builtin_sqrtf
#  include "pf_rvv_impl.h" /* IWYU pragma: export */
#endif

/*
  Single precision with eight lanes: the struct PF_OPS_EIGHT, next to the struct with four lanes
  (PF_OPS). new_setup() in src/fft/api.hpp decides which transforms run with it. The struct is in
  64-bit code only, and only if the compiler knows that a register has at least 256 bits.
  PFFFT_DISABLE_WIDE leaves the struct out.

  Shuffles between registers are slow on RISC-V, and an 8x8 transpose needs 24 of them. A strided
  segment load transposes while it loads, and takes less time than the shuffles (docs/tuning.md). So
  the functions that move whole blocks between registers and memory use the segment instructions.
*/
#if defined(__riscv_vector) && __riscv_xlen == 64 && __riscv_v_min_vlen >= 256 && \
    !defined(PFFFT_DISABLE_WIDE) &&                                               \
    ((defined(__clang__) && __clang_major__ >= 17) || (!defined(__clang__) && __GNUC__ >= 14))
#  include <cstddef> /* ptrdiff_t */
#  if defined(__clang__)
#    include <riscv_vector.h>
#  endif
namespace {
struct RvvF32x8
{
  static constexpr int lanes = 8;

  using Scalar = float;
  /* the attribute as in pf_rvv_impl.h */
  using Vec __attribute__((vector_size(8 * sizeof(Scalar)), aligned(alignof(Scalar)))) = Scalar;
  static_assert(alignof(Vec) == alignof(Scalar), "the vector type has another alignment");
  using Reg = Vec;

  union PF_MAY_ALIAS Union
  {
    Vec    v;
    Scalar f[lanes];
  };
  /* The transforms take float buffers that are aligned to 16 bytes. On the X60, such loads and stores
     cost nothing extra, also across two cache lines. */
  static constexpr int buffer_align = 16;
  static constexpr int stack_align  = 16;

  static constexpr bool interleaved_access = true; /* store_interleaved, load_interleaved */
  /* The real transforms run with eight lanes too (steps_real8.hpp). They use load_block8,
     store_block8, load_pairs, store_pairs and shift_in. */
  static constexpr bool real_transforms = true;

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
  static ALWAYS_INLINE(void) store_transpose8(Vec* v, int st, Vec r0, Vec r1, Vec r2, Vec r3,
                                              Vec r4, Vec r5, Vec r6, Vec r7, bool = false)
  {
    Scalar*         p      = reinterpret_cast<Scalar*>(v);
    const ptrdiff_t stride = st * ptrdiff_t(sizeof(Vec));
    store_columns(p, stride, r0, r1, r2, r3);
    store_columns(p + 4, stride, r4, r5, r6, r7);
  }
  /* The complex 8x8 matrix whose rows are the pairs of vectors at p: the real parts of row k at
     p[2k], the imaginary ones at p[2k + 1]. The columns are r[0..7] and i[0..7]. From1: row 0 is
     not touched. Lane 0 of the results is 0 then, and lane 0 of the inputs is ignored. */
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

  /* the lanes 1 to 7 of a, then s */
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

  /* The functions with segment instructions. load_columns loads four columns of a matrix with eight
     rows. Row k is at p + k * stride (stride in bytes). store_columns is the inverse. */
#  if defined(__clang__)
  /* Clang makes the segment instructions of these shuffles. */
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
  /* store_interleaved and load_interleaved for the real transforms. p is aligned as a pair of
     scalars. Reversed: pair j is at p + 2 * (7 - j). Group is for GCC. The X60 loads 16 floats and
     separates them with two shifts faster than with vlseg2e32, which Clang makes of shuffles. */
  template <int Group, bool Reversed> static ALWAYS_INLINE(void) store_pairs(Scalar* p, Vec a,
                                                                             Vec b)
  {
    if (Reversed) store_interleaved(reinterpret_cast<Vec*>(p), reverse8(a), reverse8(b));
    else store_interleaved(reinterpret_cast<Vec*>(p), a, b);
  }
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
  static ALWAYS_INLINE(Vec) reverse8(Vec a)
  {
    return __builtin_shufflevector(a, a, 7, 6, 5, 4, 3, 2, 1, 0);
  }
  /* The strided instructions need the intrinsics. Clang converts between Vec and the type of the
     intrinsics only through memory. This is still faster than shuffles. The variables are aligned
     to 16 bytes. Vec needs only 4, and the X60 is slower if the address is no multiple of 16. */
  static ALWAYS_INLINE(Vec) to_vec(vfloat32m1_t x)
  {
    alignas(stack_align) Vec v;
    __riscv_vse32_v_f32m1(reinterpret_cast<Scalar*>(&v), x, lanes);
    return v;
  }
  static ALWAYS_INLINE(vfloat32m1_t) from_vec(Vec v)
  {
    alignas(stack_align) const Vec x = v;
    return __riscv_vle32_v_f32m1(reinterpret_cast<const Scalar*>(&x), lanes);
  }
  static ALWAYS_INLINE(void) load_columns(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                          Vec& c2, Vec& c3)
  {
    const vfloat32m1x4_t c = __riscv_vlsseg4e32_v_f32m1x4(p, stride, lanes);
    c0                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 0));
    c1                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 1));
    c2                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 2));
    c3                     = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 3));
  }
  static ALWAYS_INLINE(void) store_columns(Scalar* p, ptrdiff_t stride, Vec c0, Vec c1, Vec c2,
                                           Vec c3)
  {
    const vfloat32m1x4_t c =
        __riscv_vcreate_v_f32m1x4(from_vec(c0), from_vec(c1), from_vec(c2), from_vec(c3));
    __riscv_vssseg4e32_v_f32m1x4(p, stride, c, lanes);
  }
  static ALWAYS_INLINE(vbool32_t) mask_from1()
  {
    return __riscv_vmsne_vx_u32m1_b32(__riscv_vid_v_u32m1(lanes), 0, lanes);
  }
  template <int Group, bool From1>
  static ALWAYS_INLINE(void) load_columns_in(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                             Vec& c2, Vec& c3)
  {
    if (From1) {
      const vfloat32m1_t   zero = __riscv_vfmv_v_f_f32m1(0, lanes);
      const vfloat32m1x4_t c    = __riscv_vlsseg4e32_v_f32m1x4_mu(
          mask_from1(), __riscv_vcreate_v_f32m1x4(zero, zero, zero, zero), p, stride, lanes);
      c0 = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 0));
      c1 = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 1));
      c2 = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 2));
      c3 = to_vec(__riscv_vget_v_f32m1x4_f32m1(c, 3));
    } else load_columns(p, stride, c0, c1, c2, c3);
  }
  template <int Group, bool From1>
  static ALWAYS_INLINE(void) store_columns_in(Scalar* p, ptrdiff_t stride, Vec c0, Vec c1, Vec c2,
                                              Vec c3)
  {
    if (From1) {
      const vfloat32m1x4_t c =
          __riscv_vcreate_v_f32m1x4(from_vec(c0), from_vec(c1), from_vec(c2), from_vec(c3));
      __riscv_vssseg4e32_v_f32m1x4_m(mask_from1(), p, stride, c, lanes);
    } else store_columns(p, stride, c0, c1, c2, c3);
  }
#  else
  /* GCC makes vrgather of the shuffles. A segment instruction needs consecutive registers. With the
     intrinsics, GCC 14 and 15 move the vectors there one by one, and the real transforms take 5 to
     17% more time on the X60. So these are asm statements, whose variables name the registers. */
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
  /* store_interleaved and load_interleaved for the real transforms. p is aligned as a pair of
     scalars, because load_pairs loads the pairs as elements of 64 bits. A CPU may refuse such a
     load at another address. Reversed: pair j is at p + 2 * (7 - j). Group, 0 to 7, is the pair of
     registers of a store: v8 and v9 to v22 and v23. If the stores of a block have different groups,
     GCC needs fewer register moves. The X60 loads 16 floats and separates them with two shifts
     faster than with vlseg2e32.
   */
  template <int Group, bool Reversed> static ALWAYS_INLINE(void) store_pairs(Scalar* p, Vec a,
                                                                             Vec b)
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
  static ALWAYS_INLINE(void) load_columns(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                          Vec& c2, Vec& c3)
  {
    load_columns_0<false>(p, stride, c0, c1, c2, c3);
  }
  static ALWAYS_INLINE(void) store_columns(Scalar* p, ptrdiff_t stride, Vec c0, Vec c1, Vec c2,
                                           Vec c3)
  {
    store_columns_0<false>(p, stride, c0, c1, c2, c3);
  }

  /* load_columns and store_columns with a choice of the registers: Group 0 to 3 has v8 to v11, v12
     to v15, v16 to v19 or v20 to v23. If the calls of a block have different groups, GCC needs
     fewer register moves. From1: without row 0. The mask is 254 then: all lanes but 0.

     The clobber of all memory in the stores, instead of an output, keeps the blocks of a loop
     apart. GCC would mix the instructions of two blocks and need more register moves. */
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
                  : "r"(p), "r"(stride), "r"(254), "m"(*reinterpret_cast<const Scalar(*)[]>(p))   \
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
                  : "r"(p), "r"(stride), "r"(254), "vr"(x0), "vr"(x1), "vr"(x2), "vr"(x3)         \
                  : "vl", "vtype", "v0", "memory");                                               \
        else                                                                                      \
          __asm__(PF_RVV_ASM("vssseg4e32.v " #a ", (%0), %1")                                     \
                  :                                                                               \
                  : "r"(p), "r"(stride), "vr"(x0), "vr"(x1), "vr"(x2), "vr"(x3)                   \
                  : "vl", "vtype", "memory");                                                     \
      }

  PF_RVV_COLUMNS(0, v8, v9, v10, v11)
  PF_RVV_COLUMNS(1, v12, v13, v14, v15)
  PF_RVV_COLUMNS(2, v16, v17, v18, v19)
  PF_RVV_COLUMNS(3, v20, v21, v22, v23)
#    undef PF_RVV_COLUMNS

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
  template <int Group, bool From1>
  static ALWAYS_INLINE(void) load_columns_in(const Scalar* p, ptrdiff_t stride, Vec& c0, Vec& c1,
                                             Vec& c2, Vec& c3)
  {
    if (Group == 0) load_columns_0<From1>(p, stride, c0, c1, c2, c3);
    else if (Group == 1) load_columns_1<From1>(p, stride, c0, c1, c2, c3);
    else if (Group == 2) load_columns_2<From1>(p, stride, c0, c1, c2, c3);
    else if (Group == 3) load_columns_3<From1>(p, stride, c0, c1, c2, c3);
  }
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
} /* namespace */
#  define PF_OPS_EIGHT RvvF32x8
#endif

#endif /* PF_RVV_F32_H */
