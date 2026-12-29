// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The steps between the passes of a complex transform and its output: cplx_finalize after the
// passes of the forward transform, cplx_preprocess before those of the backward one. The ordered
// transforms have versions of the two that are fused with zreorder. zreorder is here too, and the
// last step of the split complex transforms (split_cplx_last...).
//
// Contract: The input and the output are different arrays. Only cplx_preprocess works in place too.
// A fused function computes what its steps compute one after the other.

#ifndef PFFFT_FFT_STEPS_STEPS_COMPLEX_HPP
#define PFFFT_FFT_STEPS_STEPS_COMPLEX_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "../passes/passes.hpp"
#include "../split.hpp"
#include "cplx_block.hpp"
#include "cplx_block4.hpp"
#include "cplx_block8.hpp"
#include "pair_access.hpp"

#include <cassert>
#include <cstddef>

namespace {

// How often the compiler unrolls the loop over the lanes in zreorder. 8 unrolls the loop
// completely. For double with NEON and WebAssembly a vector is two registers, and the loop must
// not be unrolled: long transforms would be slower (docs/tuning.md). GCC does not accept a constant
// of the template in the pragma, so this one is outside.
constexpr int reorder_unroll = PF_OPS_ARITHMETIC == PF_ARITHMETIC_HALVES ? 1 : 8;

// The steps of the complex transforms: loops over the blocks (CplxBlock). The fused functions save
// a sweep over the data: they reorder each block right after its finalize step, or right before its
// preprocess step.
//
// Short: the steps for the short transforms, which load the vectors right after a step stores them.
template <class L, bool Short = false> struct CplxSteps
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;
  using Block  = CplxBlock<L>;

  static constexpr int lanes          = L::lanes;
  static constexpr int block_vecs     = L::block_vecs;
  static constexpr int block_twiddles = L::block_twiddles;

  // Three cursors over the elements of a complex transform, in the order of the elements. get()
  // gives the two vectors of the current element, advance() goes to the next one.

  // The elements one after the other in an array
  struct ArrayCursor
  {
    const Vec* src;

    ALWAYS_INLINE(const Vec*) get() const { return src; }

    ALWAYS_INLINE(void) advance(int elements = 1) { src += 2 * elements; }
  };

  // The elements in p blocks of M, as one level of a split transform leaves them. Element K is
  // element K / p of block K % p. src points to the current element, which is in block j.
  struct BlockCursor
  {
    const Vec* src;
    int        p, M;
    int        j = 0;

    ALWAYS_INLINE(const Vec*) get() const { return src; }

    ALWAYS_INLINE(void) advance()
    {
      if (++j < p) src += 2 * size_t(M);
      else {
        // from the last block back to the first one, to its next element
        j    = 0;
        src -= 2 * (size_t(p - 1) * M - 1);
      }
    }
  };

  // The elements in the leaf blocks of a composed split transform
  struct LeafCursor
  {
    const Vec* src;
    SplitPos&  pos;

    ALWAYS_INLINE(const Vec*) get() const { return src + 2 * pos.off; }

    ALWAYS_INLINE(void) advance() { pos.next(); }
  };

  // The complex finalize, and with reorder also zreorder forward. The cursor gives the elements of
  // the blocks. An iteration takes Step blocks (more than one only with reorder).
  template <int Step, class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_loop(Cursor& cursor, int blocks, Vec* out, const Vec* e,
                                                bool reorder)
  {
    assert(Step == 1 || reorder);
    const auto ordered = Block::ordered_output(out, blocks);
    for (int k = 0; k < blocks; k += Step) {
      // The compilers keep x in registers, although it is an array: its indices are constants once
      // the inner loops are unrolled.
      Reg x[Step][block_vecs];
      for (int s = 0; s < Step; ++s) {
        Block block;
        block.load_finalized(cursor, e + block_twiddles * (k + s));
        block.store(x[s]);
      }
      if (reorder) {
        if constexpr (lanes == 4) {
          // One stream after the other. The stores are here for the same reason as the loads in
          // cplx_reorder_preprocess_body.
          for (int j = 0; j < Step; ++j) INTERLEAVE2_TO(x[j][0], x[j][1], ordered.s0 + 2 * (k + j));
          for (int j = 0; j < Step; ++j) INTERLEAVE2_TO(x[j][2], x[j][3], ordered.s1 + 2 * (k + j));
          for (int j = 0; j < Step; ++j) INTERLEAVE2_TO(x[j][4], x[j][5], ordered.s2 + 2 * (k + j));
          for (int j = 0; j < Step; ++j) INTERLEAVE2_TO(x[j][6], x[j][7], ordered.s3 + 2 * (k + j));
        } else Block::store_ordered(x, ordered, k, blocks);
      } else {
        Vec* to = out + block_vecs * k;
        if constexpr (Short) {
          // GCC would make a memcpy of a loop. The loads of the memcpy are wider than the stores
          // before them, so they would have to wait.
          Block block;
          block.load(x[0]);
          block.store(to);
        } else {
          for (int j = 0; j < block_vecs; ++j) to[j] = x[0][j];
        }
      }
    }
  }

  // cplx_finalize_loop with the right number of blocks per iteration.
  //
  // lines (PASS_WHOLE_LINES): with reorder and vectors of 16 bytes, an iteration takes two blocks.
  // Then each of the four output streams gets a whole 64-byte line at a time rather than half of
  // one.
  template <class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_blocks(Cursor& cursor, int blocks, Vec* out,
                                                  const Vec* e, bool reorder, bool lines)
  {
    if (reorder && lines && sizeof(Vec) == 16 && blocks % 2 == 0)
      cplx_finalize_loop<2>(cursor, blocks, out, e, true);
    else cplx_finalize_loop<1>(cursor, blocks, out, e, reorder);
  }

  // The step of the complex transforms after the forward passes
  static ALWAYS_INLINE(void) cplx_finalize_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    assert(in != out);
    ArrayCursor cursor{in};
    cplx_finalize_blocks(cursor, Ncvec / lanes, out, e, false, false);
  }

  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_finalize(int Ncvec, const Vec* in, Vec* out,
                                                         const Vec* e)
  {
    cplx_finalize_body(Ncvec, in, out, e);
  }

  // cplx_finalize, then zreorder forward. lines: see cplx_finalize_blocks.
  static ALWAYS_INLINE(void) cplx_finalize_reorder_body(int Ncvec, const Vec* in, Vec* out,
                                                        const Vec* e, bool lines)
  {
    assert(in != out);
    ArrayCursor cursor{in};
    cplx_finalize_blocks(cursor, Ncvec / lanes, out, e, true, lines);
  }

  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_finalize_reorder(int Ncvec, const Vec* in, Vec* out,
                                                                 const Vec* e, bool lines)
  {
    cplx_finalize_reorder_body(Ncvec, in, out, e, lines);
  }

  // The inverse of cplx_finalize, but the results are larger by the factor `lanes`. It runs before
  // the backward passes. In place too: it loads a whole block before it stores the block.
  static ALWAYS_INLINE(void) cplx_preprocess_body(int Ncvec, const Vec* in, Vec* out, const Vec* e)
  {
    constexpr BlockStore way    = Short ? BlockStore::whole : BlockStore::plain;
    const int            blocks = Ncvec / lanes;
    for (int k = 0; k < blocks; ++k) {
      Block block;
      block.load(in + block_vecs * k);
      block.preprocess(e + block_twiddles * k);
      block.template store_transposed<way>(out + block_vecs * k);
    }
  }

  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                           const Vec* e)
  {
    cplx_preprocess_body(Ncvec, in, out, e);
  }

  // zreorder backward, then cplx_preprocess
  static ALWAYS_INLINE(void) cplx_reorder_preprocess_body(int Ncvec, const Vec* in, Vec* out,
                                                          const Vec* e)
  {
    constexpr BlockStore way    = Short ? BlockStore::whole : BlockStore::ordered;
    const int            blocks = Ncvec / lanes;
    assert(in != out);
    // not const: GCC would keep the pointers in memory and load them for each block
    auto ordered = Block::ordered_input(in, blocks);
    for (int k = 0; k < blocks; ++k) {
      Block block;
      if constexpr (lanes == 4) {
        // The loads are not in a function of the block. With one, Apple's Clang computes the
        // addresses in another way, and the loop is slower on an M2 (docs/tuning.md).
        UNINTERLEAVE2_FROM(ordered.s0 + 2 * k, block.r0, block.i0);
        UNINTERLEAVE2_FROM(ordered.s1 + 2 * k, block.r1, block.i1);
        UNINTERLEAVE2_FROM(ordered.s2 + 2 * k, block.r2, block.i2);
        UNINTERLEAVE2_FROM(ordered.s3 + 2 * k, block.r3, block.i3);
      } else block.load_ordered(ordered, k, blocks);
      block.preprocess(e + block_twiddles * k);
      block.template store_transposed<way>(out + block_vecs * k);
    }
  }

  static PF_ALIGN_STACK NEVER_INLINE(void) cplx_reorder_preprocess(int Ncvec, const Vec* in,
                                                                   Vec* out, const Vec* e)
  {
    cplx_reorder_preprocess_body(Ncvec, in, out, e);
  }

  // The last step of a split complex transform (Transform::split_cplx): the interleave of its
  // blocks, fused with the step after it. The cursor gives the elements in their final order. That
  // step is
  // - for a forward transform cplx_finalize, or with reorder cplx_finalize_reorder;
  // - for a backward transform the INTERLEAVE2 of the real and the imaginary parts.
  template <class Cursor>
  static ALWAYS_INLINE(void) split_cplx_last_sweep(Cursor& cursor, int Ncvec, Vec* out,
                                                   const Vec* e, Direction direction, bool reorder,
                                                   bool lines)
  {
    // With the forward steps first, or with == PFFFT_BACKWARD, GCC 14 keeps more values of the
    // forward steps on the stack on 32-bit Arm.
    if (direction != PFFFT_FORWARD) {
      for (int k = 0; k < Ncvec; ++k) {
        const Vec* element = cursor.get();
        INTERLEAVE2(element[0], element[1], out[2 * k], out[2 * k + 1]);
        cursor.advance();
      }
    } else cplx_finalize_blocks(cursor, Ncvec / lanes, out, e, reorder, lines);
  }

  // split_cplx_last_sweep for the blocks of the top level
  static NEVER_INLINE(void) split_cplx_last(const Plan& plan, const Vec* src, Vec* out,
                                            const Vec* e, Direction direction, bool reorder,
                                            bool lines)
  {
    assert(src != out);
    const int   p = plan.first()->ip, M = plan.first()->ido;
    BlockCursor cursor{src, p, M};
    split_cplx_last_sweep(cursor, p * M, out, e, direction, reorder, lines);
  }

  // The same for the leaf blocks of a composed transform, which has two levels or more
  static NEVER_INLINE(void) split_cplx_last_composed(const Plan& plan, const Vec* src, Vec* out,
                                                     const Vec* e, Direction direction,
                                                     bool reorder, bool lines)
  {
    assert(src != out);
    SplitPos pos;
    pos.init(plan.first(), plan.levels);
    LeafCursor cursor{src, pos};
    split_cplx_last_sweep(cursor, plan.length(), out, e, direction, reorder, lines);
  }

  // zreorder of the complex transforms: from the internal order of a transform's output to the
  // canonical order, and back. The input and the output are different arrays.
  static ALWAYS_INLINE(void) zreorder(ptrdiff_t blocks, const Vec* in, Vec* out,
                                      Direction direction)
  {
    // Element q of block k in the internal order is element k + q * blocks in the canonical
    // one. The results go through a and b, so that the compiler stores them in the order of the
    // addresses, which is faster (docs/tuning.md).
    auto move_element = [&](ptrdiff_t k, int q) ALWAYS_INLINE_LAMBDA {
      const ptrdiff_t i = lanes * k + q, c = k + q * blocks;  // internal, canonical
      Reg             a, b;
      if constexpr (L::interleaved_access) {  // one instruction, so there is no order
        if (direction == PFFFT_FORWARD)
          Ops::store_interleaved(out + 2 * c, in[2 * i], in[2 * i + 1]);
        else Ops::load_interleaved(in + 2 * c, out[2 * i], out[2 * i + 1]);
      } else if (direction == PFFFT_FORWARD) {
        INTERLEAVE2(in[2 * i], in[2 * i + 1], a, b);
        out[2 * c]     = a;
        out[2 * c + 1] = b;
      } else {
        UNINTERLEAVE2(in[2 * c], in[2 * c + 1], a, b);
        out[2 * i]     = a;
        out[2 * i + 1] = b;
      }
    };
    if constexpr (L::interleaved_access) {
      // The loop below reads eight streams at a time in the backward direction. For arrays of
      // more than 32 KiB, reading one stream after the other is faster (docs/tuning.md).
      if (direction == PFFFT_BACKWARD && L::block_vecs * blocks * sizeof(Vec) > 32768) {
        for (int q = 0; q < lanes; ++q)
          for (ptrdiff_t k = 0; k < blocks; ++k) move_element(k, q);
        return;
      }
    }
    for (ptrdiff_t k = 0; k < blocks; ++k) {
#pragma GCC unroll reorder_unroll
      for (int q = 0; q < lanes; ++q) move_element(k, q);
    }
  }
};

}  // namespace

#endif  // PFFFT_FFT_STEPS_STEPS_COMPLEX_HPP
