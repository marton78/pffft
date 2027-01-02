// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The real pass of radix 4, `RealPass<L, 4>`.

`passes.hpp` calls its function `call()`. The comment at the top of `radix_real_2_3.hpp` explains
what a real pass computes and in which order a block is stored. `CplxPass` in `radix.hpp` describes
`call()` and the other parts of these structs.

`butterflies.hpp` explains rows, blocks, legs and pairs, the names of the variables, and where the
twiddles of a leg and a pair are in `wa`. It also has `keep_pointers()` and the functions
`wide_...()`. `pass_policy.hpp` has the flags, `with_flags()`, `prefetch()` and `prefetch_rows()`.
The macros compute with whole vectors. `simd/pf_ops.h` defines them. For example, `SVMADD(f,v,c)` is
`c+f*v` and `SVNMADD(f,v,c)` is `c-f*v`, where f is a scalar. `VCPLXMUL(ar,ai,br,bi)` multiplies the
complex number in ar and ai by b and overwrites ar and ai with the product. `VCPLXMULCONJ` does the
same with the conjugate of b.

`split.hpp` uses `firstf()` and `firstb()` too.
*/

#ifndef PFFFT_FFT_PASSES_RADIX_REAL_4_HPP
#define PFFFT_FFT_PASSES_RADIX_REAL_4_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "../math_constants.hpp"
#include "butterflies.hpp"
#include "pass_policy.hpp"
#include "radix.hpp"

#include <cstddef>

namespace {
/**
The real pass of radix 4. It handles any `ido`, odd or even.

For each block, there are three parts: the first elements of the rows, the pairs, and the last
elements if `ido` is even. FFTPACK has one loop over all blocks for each part. The pass has four
versions of these loops. `bodyf()` and `bodyb()` choose one of them:

- **the loops of FFTPACK**, in `bodyf()` and `bodyb()`
- **block by block**, in `rowsf()` and `rowsb()`: all three parts of a block before those of the
  next block
- **whole lines**, also in `rowsf()` and `rowsb()`: block by block, and the stores fill whole cache
  lines
- **two rows per register**, in `rows2f()` and `rows2b()`: two blocks at a time, in registers of
  twice the width

All four versions do the same operations on the values of a lane, so their results are the same
bits.

## When the pass goes block by block

Each loop of FFTPACK goes through the whole arrays. If the rows are short, the same cache lines are
read and written up to three times. For vectors of 16 bytes and `ido` = 4, a row is one line, and
each of the three loops touches this line. For `ido` = 16, a row has four lines. The loop for the
pairs touches all four. The loops for the first and the last elements touch one line each. These are
six lines instead of four, 1.5 times as many. The loops block by block go through the arrays only
once.

If the rows are long, the loops for the first and the last elements touch only few lines. So the
pass goes block by block only if a row has at most `row_max_bytes`.

On 64-bit Arm, the input of the pass must also have at least `block_loop_min_bytes`. This is the
size of the L1 data cache of most of these cores. If the data fit into this cache, the loops block
by block make many transforms slower. `docs/tuning.md` has the measurements for both limits.

With `PASS_WHOLE_LINES` the limits do not count: the pass goes block by block for every even `ido`.

## The kernels

`radf4<F>()` and `radb4<F>()` are the kernels, for these flags F:

    0                   no flags
    PASS_WHOLE_LINES    only if L::whole_lines
    PASS_TWO_ROWS       only if L::has_wide_rows and wide_real_rows

If `L::prefetch` is set, `PASS_PREFETCH` can be added to each of the three. But most builds have
the kernels for whole lines only with it (`with_line_flags()` in `pass_policy.hpp`).

In the inlined functions, `flags` and `lines` are arguments and not template parameters as in the
other passes. The callers pass constants. With template parameters, Clang changes the loops of
`radb4()` that store whole lines on x86-64: the loop for `ido` = 4 gets longer and uses the stack
more, and the loop for longer rows gets shorter.

@tparam L  the layout
*/
template <class L> struct RealPass<L, 4>
{
  using Ops     = Ops_t<L>;
  using Vec     = Vec_t<L>;
  using Reg     = Reg_t<L>;
  using Scalar  = Scalar_t<L>;
  using Wide    = Wide_t<L>;
  using WideVec = WideVec_t<L>;

  /// The vectors in a cache line of 64 bytes: 4 or 2 in the layouts that have `PASS_WHOLE_LINES`.
  static constexpr int per_line = 64 / sizeof(Vec);

  /// Whether the kernels with `PASS_TWO_ROWS` are built.
  static constexpr bool wide_rows = L::has_wide_rows && wide_real_rows;

  /// `bodyf()` and `bodyb()` go block by block if `ido` is even, a row has at most `row_max_bytes`,
  /// and the input of the pass has at least `block_loop_min_bytes`. The comment of the struct gives
  /// the reasons.
  ///
  /// Each of the two functions has this test in an `if` of its own. If an inline function returned
  /// the answer, Clang would compile the passes to larger code.
  static constexpr size_t row_max_bytes        = 2048;
  static constexpr size_t block_loop_min_bytes = arm64_target ? 64 * 1024 : 0;

  /// The forward butterfly for the first elements of the rows.
  /// @param x0, x1, x2, x3  the first elements of the legs 0 to 3
  /// @param y0, y2          the first elements of the rows 0 and 2 of the block
  /// @param y1, y3          the last elements of the rows 1 and 3 of the block
  static ALWAYS_INLINE(void) firstf(Reg x0, Reg x1, Reg x2, Reg x3, Reg& y0, Reg& y1, Reg& y2,
                                    Reg& y3)
  {
    const Reg tr1 = VADD(x1, x3);
    const Reg tr2 = VADD(x0, x2);
    y1            = VSUB(x0, x2);
    y2            = VSUB(x3, x1);
    y0            = VADD(tr1, tr2);
    y3            = VSUB(tr2, tr1);
  }

  /// The same butterfly, with the loads and the stores.
  /// @param leg0      row k of leg 0
  /// @param leg_size  the vectors in a leg. `split.hpp` has this distance as a `size_t`, so the
  ///                  type here is `ptrdiff_t` and not `int`.
  /// @param block     the block k of the output
  /// @param ido       the vectors in a row
  static ALWAYS_INLINE(void) firstf(const Vec* leg0, ptrdiff_t leg_size, Vec* block, int ido)
  {
    Reg y0, y1, y2, y3;
    firstf(leg0[0], leg0[leg_size], leg0[2 * leg_size], leg0[3 * leg_size], y0, y1, y2, y3);
    block[0]           = y0;
    block[2 * ido - 1] = y1;
    block[2 * ido]     = y2;
    block[4 * ido - 1] = y3;
  }

  /// The forward butterfly for the last elements of the rows, if `ido` is even. The outputs are the
  /// two complex numbers X_0 = `y0` + i*`y1` and X_1 = `y2` + i*`y3`. The comment of the radix-3
  /// pass in `radix_real_2_3.hpp` has the formulas for them.
  /// @param x0, x1, x2, x3  the last elements of the legs 0 to 3
  /// @param y0, y2          the last elements of the rows 0 and 2 of the block
  /// @param y1, y3          the first elements of the rows 1 and 3 of the block
  static ALWAYS_INLINE(void) lastf(Reg x0, Reg x1, Reg x2, Reg x3, Reg& y0, Reg& y1, Reg& y2,
                                   Reg& y3)
  {
    static const Scalar minus_hsqt2 = Scalar(-M_SQRT1_2);  // -sin(pi/4) = -1/sqrt(2)
    const Reg           ti1         = SVMUL(minus_hsqt2, VADD(x1, x3));
    const Reg           tr1         = SVMUL(minus_hsqt2, VSUB(x3, x1));
    y0                              = VADD(tr1, x0);
    y2                              = VSUB(x0, tr1);
    y1                              = VSUB(ti1, x2);
    y3                              = VADD(ti1, x2);
  }

  /// The same butterfly, with the loads and the stores.
  /// @param leg0      row k of leg 0
  /// @param leg_size  the vectors in a leg
  /// @param block     the block k of the output
  /// @param ido       the vectors in a row, an even number
  static ALWAYS_INLINE(void) lastf(const Vec* leg0, int leg_size, Vec* block, int ido)
  {
    Reg        y0, y1, y2, y3;
    const Vec* last = leg0 + ido - 1;
    lastf(last[0], last[leg_size], last[2 * leg_size], last[3 * leg_size], y0, y1, y2, y3);
    block[ido - 1]     = y0;
    block[ido]         = y1;
    block[3 * ido - 1] = y2;
    block[3 * ido]     = y3;
  }

  /// The backward butterfly for the first elements of the rows.
  /// @param x0, x2          the first elements of the rows 0 and 2 of the block
  /// @param x1, x3          the last elements of the rows 1 and 3 of the block
  /// @param y0, y1, y2, y3  the first elements of the legs 0 to 3
  static ALWAYS_INLINE(void) firstb(Reg x0, Reg x1, Reg x2, Reg x3, Reg& y0, Reg& y1, Reg& y2,
                                    Reg& y3)
  {
    static const Scalar two = 2;
    const Reg           tr3 = SVMUL(two, x1);
    const Reg           tr2 = VADD(x0, x3);
    const Reg           tr1 = VSUB(x0, x3);
    const Reg           tr4 = SVMUL(two, x2);
    y0                      = VADD(tr2, tr3);
    y2                      = VSUB(tr2, tr3);
    y1                      = VSUB(tr1, tr4);
    y3                      = VADD(tr1, tr4);
  }

  /// The same butterfly, with the loads and the stores.
  /// @param block     the block k of the input
  /// @param ido       the vectors in a row
  /// @param leg0      row k of leg 0
  /// @param leg_size  the vectors in a leg. For the type, see `firstf()`.
  static ALWAYS_INLINE(void) firstb(const Vec* block, int ido, Vec* leg0, ptrdiff_t leg_size)
  {
    Reg y0, y1, y2, y3;
    firstb(block[0], block[2 * ido - 1], block[2 * ido], block[4 * ido - 1], y0, y1, y2, y3);
    leg0[0]            = y0;
    leg0[leg_size]     = y1;
    leg0[2 * leg_size] = y2;
    leg0[3 * leg_size] = y3;
  }

  /// The backward butterfly for the last elements of the rows, if `ido` is even. The inputs are in
  /// the order of the outputs of `lastf()`.
  /// @param x0, x2          the last elements of the rows 0 and 2 of the block
  /// @param x1, x3          the first elements of the rows 1 and 3 of the block
  /// @param y0, y1, y2, y3  the last elements of the legs 0 to 3
  static ALWAYS_INLINE(void) lastb(Reg x0, Reg x1, Reg x2, Reg x3, Reg& y0, Reg& y1, Reg& y2,
                                   Reg& y3)
  {
    static const Scalar minus_sqrt2 = Scalar(-M_SQRT2);  // -2*sin(pi/4) = -sqrt(2)
    const Reg           tr1         = VSUB(x0, x2);
    const Reg           tr2         = VADD(x0, x2);
    const Reg           ti1         = VADD(x3, x1);
    const Reg           ti2         = VSUB(x3, x1);
    y0                              = VADD(tr2, tr2);
    y1                              = SVMUL(minus_sqrt2, VSUB(ti1, tr1));
    y2                              = VADD(ti2, ti2);
    y3                              = SVMUL(minus_sqrt2, VADD(ti1, tr1));
  }

  /// The same butterfly, with the loads and the stores.
  /// @param block     the block k of the input
  /// @param ido       the vectors in a row, an even number
  /// @param leg0      row k of leg 0
  /// @param leg_size  the vectors in a leg
  static ALWAYS_INLINE(void) lastb(const Vec* block, int ido, Vec* leg0, int leg_size)
  {
    Reg y0, y1, y2, y3;
    lastb(block[ido - 1], block[ido], block[3 * ido - 1], block[3 * ido], y0, y1, y2, y3);
    Vec* last          = leg0 + ido - 1;
    last[0]            = y0;
    last[leg_size]     = y1;
    last[2 * leg_size] = y2;
    last[3 * leg_size] = y3;
  }

  /**
  The forward butterfly for one pair. It stores each output as soon as it is computed.

  `bodyf()` lets it store into the block, `rowsf()` into a local array `o`. There, `o[2*j]` is the
  real part and `o[2*j+1]` the imaginary part for row j.

  @param x           the pair of leg 0
  @param s           the distance from one leg to the next, in vectors (`leg_size`)
  @param w1, w2, w3  the twiddles (re, im) of the pair, for the legs 1 to 3
  @param y0, y2      the pairs of the rows 0 and 2 of the block
  @param y1, y3      the mirrored pairs of the rows 1 and 3 of the block, the elements ic-1 and ic
  */
  static ALWAYS_INLINE(void) bflyf(const Vec* RESTRICT x, int s, const Scalar* RESTRICT w1,
                                   const Scalar* RESTRICT w2, const Scalar* RESTRICT w3,
                                   Vec* RESTRICT y0, Vec* RESTRICT y1, Vec* RESTRICT y2,
                                   Vec* RESTRICT y3)
  {
    Reg cr1 = x[s], ci1 = x[s + 1];
    VCPLXMULCONJ(cr1, ci1, LD_PS1(w1[0]), LD_PS1(w1[1]));
    Reg cr2 = x[2 * s], ci2 = x[2 * s + 1];
    VCPLXMULCONJ(cr2, ci2, LD_PS1(w2[0]), LD_PS1(w2[1]));
    Reg cr3 = x[3 * s], ci3 = x[3 * s + 1];
    VCPLXMULCONJ(cr3, ci3, LD_PS1(w3[0]), LD_PS1(w3[1]));
    // z_0 is the pair of leg 0, and z_j = cr_j + i*ci_j is that of leg j times the conjugate of its
    // twiddle (radix_real_2_3.hpp, at the top). The butterfly computes
    //     f_0, f_2 = (tr2 +- tr1) + i*(ti2 +- ti1)
    //     f_1, f_3 = (tr3 +- ti4) + i*(ti3 +- tr4)
    // Row 0 gets f_0 and row 2 gets f_1. The rows 1 and 3 get the conjugates of f_3 and f_2.
    const Reg tr1 = VADD(cr1, cr3);
    const Reg tr4 = VSUB(cr3, cr1);
    const Reg tr2 = VADD(x[0], cr2);
    const Reg tr3 = VSUB(x[0], cr2);
    y0[0]         = VADD(tr1, tr2);
    y3[0]         = VSUB(tr2, tr1);
    const Reg ti1 = VADD(ci1, ci3);
    const Reg ti4 = VSUB(ci1, ci3);
    y2[0]         = VADD(ti4, tr3);
    y1[0]         = VSUB(tr3, ti4);
    const Reg ti2 = VADD(x[1], ci2);
    const Reg ti3 = VSUB(x[1], ci2);
    y0[1]         = VADD(ti1, ti2);
    y3[1]         = VSUB(ti1, ti2);
    y2[1]         = VADD(tr4, ti3);
    y1[1]         = VSUB(tr4, ti3);
  }

  /// Stores a line of four vectors.
  /// @param line            the start of the line
  /// @param v0, v1, v2, v3  the vectors
  static ALWAYS_INLINE(void) store_line(Vec* line, Reg v0, Reg v1, Reg v2, Reg v3)
  {
    line[0] = v0;
    line[1] = v1;
    line[2] = v2;
    line[3] = v3;
  }

  /// Stores a line of two vectors.
  /// @param line    the start of the line
  /// @param v0, v1  the vectors
  static ALWAYS_INLINE(void) store_line(Vec* line, Reg v0, Reg v1)
  {
    line[0] = v0;
    line[1] = v1;
  }

  /**
  The loops of the forward pass block by block, for an even `ido`.

  The rows 0 and 2 of the block are filled from the first element to the last. The rows 1 and 3 have
  the mirrored pairs, so they are filled from the last element to the first.

  Without `lines`, the outputs of each butterfly are stored at once. With `lines`, each step of the
  loop stores one whole line of each row. This takes two pairs if a line has four vectors, and one
  pair if it has two.

  The first vector that a row gets is not in a pair: it comes from `firstf()`. So the pairs do not
  fit into the lines. Each step has one vector for each row that belongs to the next line. It keeps
  these vectors in `c0` to `c3`, for the rows 0 to 3, and the next step stores them. Before the
  loop, `c0` to `c3` come from `firstf()`. The vectors that the rows get at the very end come from
  `lastf()`, in `e0` to `e3`. An example with `ido` = 8 and four vectors in a line, where "2re, 2im"
  are the outputs of the pair i = 2:

      row 0    first line     firstf  2re  2im  4re     the elements 0 to 3
               second line    4im  6re  6im  lastf      the elements 4 to 7
      row 1    first line     4im  2re  2im  firstf     the elements 4 to 7
               second line    lastf  6re  6im  4re      the elements 0 to 3

  The first line is stored before the second one.

  @param ido, l1        the vectors in a row, and the number of blocks
  @param cc, ch         the input and the output
  @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  @param flags          the flags. Only `PASS_PREFETCH` has an effect.
  @param lines          whether to store whole lines. `ido` must then be a multiple of `per_line`.
                        The lines are lines of the cache if `ch` is aligned to 64 bytes.
  */
  static ALWAYS_INLINE(void) rowsf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int flags, const bool lines)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += ido) {
      const Vec* RESTRICT leg0 = cc + k;
      Vec* RESTRICT       ch0  = ch + 4 * k;
      Vec* RESTRICT       ch1  = ch0 + ido;
      Vec* RESTRICT       ch2  = ch0 + 2 * ido;
      Vec* RESTRICT       ch3  = ch0 + 3 * ido;
      Reg                 o[8], q[8], c0, c1, c2, c3, e0, e1, e2, e3;
      // The first and the last elements are read from cc: with leg0, Clang keeps more addresses on
      // the stack in the loops of whole lines.
      firstf(cc[k], cc[k + leg_size], cc[k + 2 * leg_size], cc[k + 3 * leg_size], c0, c1, c2, c3);
      if (lines && per_line == 4) {
        // The pairs i and i+2 give the vectors i-2 to i+1 of the rows 0 and 2, and the vectors ic-2
        // to ic+1 of the rows 1 and 3. The arrays o and q have the pairs of the four rows.
        for (int i = 2; i < ido - 2; i += 4) {
          const int ic = ido - i;
          if (flags & PASS_PREFETCH) {
            prefetch<L, +1>(ch0 + i - 2, ch2 + i - 2);
            prefetch<L, -1>(ch1 + ic - 2, ch3 + ic - 2);
          }
          bflyf(leg0 + i - 1, leg_size, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, o, o + 2, o + 4,
                o + 6);
          bflyf(leg0 + i + 1, leg_size, wa1 + i, wa2 + i, wa3 + i, q, q + 2, q + 4, q + 6);
          store_line(ch0 + i - 2, c0, o[0], o[1], q[0]);
          c0 = q[1];
          store_line(ch2 + i - 2, c2, o[4], o[5], q[4]);
          c2 = q[5];
          store_line(ch1 + ic - 2, q[3], o[2], o[3], c1);
          c1 = q[2];
          store_line(ch3 + ic - 2, q[7], o[6], o[7], c3);
          c3 = q[6];
        }
        // The last pair, i = ido-2. It is stored below, together with the last elements.
        bflyf(leg0 + ido - 3, leg_size, wa1 + ido - 4, wa2 + ido - 4, wa3 + ido - 4, o, o + 2,
              o + 4, o + 6);
      } else if (lines) {
        // The pair i gives the vectors i-2 and i-1 of the rows 0 and 2, and the vectors ic and ic+1
        // of the rows 1 and 3.
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          if (flags & PASS_PREFETCH) {
            prefetch<L, +1>(ch0 + i - 2, ch2 + i - 2);
            prefetch<L, -1>(ch1 + ic, ch3 + ic);
          }
          bflyf(leg0 + i - 1, leg_size, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, o, o + 2, o + 4,
                o + 6);
          store_line(ch0 + i - 2, c0, o[0]);
          c0 = o[1];
          store_line(ch2 + i - 2, c2, o[4]);
          c2 = o[5];
          store_line(ch1 + ic, o[3], c1);
          c1 = o[2];
          store_line(ch3 + ic, o[7], c3);
          c3 = o[6];
        }
      } else {
        ch0[0]       = c0;
        ch2[0]       = c2;
        ch1[ido - 1] = c1;
        ch3[ido - 1] = c3;
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          if (flags & PASS_PREFETCH) {
            prefetch<L, +1>(ch0 + i - 1, ch2 + i - 1);
            prefetch<L, -1>(ch1 + ic - 1, ch3 + ic - 1);
          }
          bflyf(leg0 + i - 1, leg_size, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, o, o + 2, o + 4,
                o + 6);
          ch0[i - 1]  = o[0];
          ch3[ic - 1] = o[6];
          ch2[i - 1]  = o[4];
          ch1[ic - 1] = o[2];
          ch0[i]      = o[1];
          ch3[ic]     = o[7];
          ch2[i]      = o[5];
          ch1[ic]     = o[3];
        }
      }
      lastf(cc[ido - 1 + k], cc[ido - 1 + k + leg_size], cc[ido - 1 + k + 2 * leg_size],
            cc[ido - 1 + k + 3 * leg_size], e0, e1, e2, e3);
      if (lines && per_line == 4) {
        store_line(ch0 + ido - 4, c0, o[0], o[1], e0);
        store_line(ch2 + ido - 4, c2, o[4], o[5], e2);
        store_line(ch1, e1, o[2], o[3], c1);
        store_line(ch3, e3, o[6], o[7], c3);
      } else if (lines) {
        store_line(ch0 + ido - 2, c0, e0);
        store_line(ch2 + ido - 2, c2, e2);
        store_line(ch1, e1, c1);
        store_line(ch3, e3, c3);
      } else {
        ch0[ido - 1] = e0;
        ch2[ido - 1] = e2;
        ch1[0]       = e1;
        ch3[0]       = e3;
      }
    }
  }

  /**
  The loops of the forward pass with two rows per register, for an even `ido` > 2 and an even `l1`.

  Each step handles two blocks, one after the other in the output. A register has the vectors of
  both blocks (`L::has_wide` in `layout.hpp`). The inputs for the second block are `ido` vectors
  after those for the first one, and its outputs 4*`ido` vectors after those of the first one. The
  first and the last elements are computed for one block at a time, with one vector per register.

  @param ido, l1        the vectors in a row, and the number of blocks
  @param cc, ch         the input and the output
  @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  @param flags          the flags. Only `PASS_PREFETCH` has an effect.
  */
  static ALWAYS_INLINE(void) rows2f(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                    const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                    const Scalar* RESTRICT wa3, const int flags)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += 2 * ido) {
      const Vec*    leg0  = cc + k;
      Vec* RESTRICT block = ch + 4 * k;
      // the pairs of the legs 0 and 2; those of the legs 1 and 3 are leg_size after them
      const Vec *x0 = leg0 + 1, *x2 = x0 + 2 * leg_size;
      // the pairs of the rows 0 and 2 and the mirrored pairs of the rows 1 and 3
      Vec *y0 = block + 1, *y2 = block + 2 * ido + 1;
      Vec *y1 = block + 2 * ido - 3, *y3 = block + 4 * ido - 3;
      firstf(leg0, leg_size, block, ido);
      firstf(leg0 + ido, leg_size, block + 4 * ido, ido);
      for (int i = 2; i < ido; i += 2, x0 += 2, x2 += 2, y0 += 2, y2 += 2, y1 -= 2, y3 -= 2) {
        if (flags & PASS_PREFETCH) {
          prefetch<L, +1>(y0, y0 + 4 * ido, y2, y2 + 4 * ido);
          prefetch<L, -1>(y1, y1 + 4 * ido, y3, y3 + 4 * ido);
        }
        // The same butterfly as in bflyf(), for two blocks.
        WideVec cr1 = Wide::load2(x0 + leg_size, x0 + leg_size + ido);
        WideVec ci1 = Wide::load2(x0 + leg_size + 1, x0 + leg_size + ido + 1);
        wide_cplxmulconj<L>(cr1, ci1, wa1 + i - 2);
        WideVec cr2 = Wide::load2(x2, x2 + ido);
        WideVec ci2 = Wide::load2(x2 + 1, x2 + ido + 1);
        wide_cplxmulconj<L>(cr2, ci2, wa2 + i - 2);
        WideVec cr3 = Wide::load2(x2 + leg_size, x2 + leg_size + ido);
        WideVec ci3 = Wide::load2(x2 + leg_size + 1, x2 + leg_size + ido + 1);
        wide_cplxmulconj<L>(cr3, ci3, wa3 + i - 2);
        const WideVec xr0 = Wide::load2(x0, x0 + ido);
        const WideVec xi0 = Wide::load2(x0 + 1, x0 + ido + 1);
        const WideVec tr1 = Wide::add(cr1, cr3);
        const WideVec tr4 = Wide::sub(cr3, cr1);
        const WideVec tr2 = Wide::add(xr0, cr2);
        const WideVec tr3 = Wide::sub(xr0, cr2);
        Wide::store2(y0, y0 + 4 * ido, Wide::add(tr1, tr2));
        Wide::store2(y3, y3 + 4 * ido, Wide::sub(tr2, tr1));
        const WideVec ti1 = Wide::add(ci1, ci3);
        const WideVec ti4 = Wide::sub(ci1, ci3);
        Wide::store2(y2, y2 + 4 * ido, Wide::add(ti4, tr3));
        Wide::store2(y1, y1 + 4 * ido, Wide::sub(tr3, ti4));
        const WideVec ti2 = Wide::add(xi0, ci2);
        const WideVec ti3 = Wide::sub(xi0, ci2);
        Wide::store2(y0 + 1, y0 + 4 * ido + 1, Wide::add(ti1, ti2));
        Wide::store2(y3 + 1, y3 + 4 * ido + 1, Wide::sub(ti1, ti2));
        Wide::store2(y2 + 1, y2 + 4 * ido + 1, Wide::add(tr4, ti3));
        Wide::store2(y1 + 1, y1 + 4 * ido + 1, Wide::sub(tr4, ti3));
        keep_pointers(x0, x2, y0, y2, y1, y3);
      }
      lastf(leg0, leg_size, block, ido);
      lastf(leg0 + ido, leg_size, block + 4 * ido, ido);
    }
  }

  /**
  The loops of the forward pass. The function takes the first of these cases that applies:

  1. With `PASS_TWO_ROWS`: `rows2f()`.
  2. With `PASS_WHOLE_LINES` and an even `ido`: `rowsf()`. It stores whole lines if `ido` is a
     multiple of `per_line`. Otherwise a row does not consist of whole lines, and it stores the
     outputs of each butterfly at once.
  3. With an even `ido` within the limits for the loops block by block: `rowsf()`.
  4. Otherwise: one loop over all blocks for the first elements, one for the pairs and one for the
     last elements. If `ido` is 1, there are only first elements. If it is 2, there are no pairs. If
     it is 3, each row has one pair, and the loop over the pairs is written without an inner loop.

  @param ido, l1        the vectors in a row, and the number of blocks
  @param cc, ch         the input and the output
  @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  @param flags          the flags
  */
  static ALWAYS_INLINE(void) bodyf(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int flags)
  {
    const int leg_size = l1 * ido;
    if constexpr (wide_rows) {
      if (flags & PASS_TWO_ROWS) {
        assume(ido % 2 == 0 && ido > 2 && l1 % 2 == 0);
        rows2f(ido, l1, cc, ch, wa1, wa2, wa3, flags);
        return;
      }
    }
    if (ido % 2 == 0 && (flags & PASS_WHOLE_LINES)) {
      if (ido % per_line == 0) rowsf(ido, l1, cc, ch, wa1, wa2, wa3, flags, true);
      else rowsf(ido, l1, cc, ch, wa1, wa2, wa3, flags, false);
      return;
    }
    if (ido % 2 == 0 && size_t(ido) * sizeof(Vec) <= row_max_bytes &&
        (block_loop_min_bytes == 0 || size_t(4) * l1 * ido * sizeof(Vec) >= block_loop_min_bytes))
    {
      rowsf(ido, l1, cc, ch, wa1, wa2, wa3, flags, false);
      return;
    }
    Vec* block = ch;
    for (int k = 0; k < leg_size; k += ido, block += 4 * ido) firstf(cc + k, leg_size, block, ido);
    if (ido < 2) return;
    if (ido == 3) {
      // one pair in each row: i = 2, ic = 1
      for (int k = 0; k < leg_size; k += 3) {
        if (one_pair_flags<L>(flags) & PASS_PREFETCH) prefetch_rows<L, 4>(ch + 4 * k + 1, 3);
        bflyf(cc + k + 1, leg_size, wa1, wa2, wa3, ch + 4 * k + 1, ch + 4 * k + 3, ch + 4 * k + 7,
              ch + 4 * k + 9);
      }
      return;
    }
    if (ido != 2) {
      for (int k = 0; k < leg_size; k += ido) {
        // the rows 0 to 3 of the block
        Vec* ch0 = ch + 4 * k;
        Vec* ch1 = ch + 4 * k + ido;
        Vec* ch2 = ch + 4 * k + 2 * ido;
        Vec* ch3 = ch + 4 * k + 3 * ido;
        for (int i = 2; i < ido; i += 2) {
          const int ic = ido - i;
          if (flags & PASS_PREFETCH) {
            prefetch<L, +1>(ch0 + i - 1, ch2 + i - 1);
            prefetch<L, -1>(ch1 + ic - 1, ch3 + ic - 1);
          }
          bflyf(cc + k + i - 1, leg_size, wa1 + i - 2, wa2 + i - 2, wa3 + i - 2, ch0 + i - 1,
                ch1 + ic - 1, ch2 + i - 1, ch3 + ic - 1);
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < leg_size; k += ido) lastf(cc + k, leg_size, ch + 4 * k, ido);
  }

  /**
  The backward butterfly for one pair. It stores each output as soon as it is computed.

  `bodyb()` lets it store into the legs, `rowsb()` into a local array with `ds` = 2. In scalar code
  for RISC-V with Clang, `rowsb()` lets it store into the legs too.

  The function takes i and the arrays of the twiddles. If it took pointers to the twiddles of the
  pair, as `bflyf()` does, Clang would make the loop of `rowsb()` longer for 64-bit Arm.

  @param block          the block
  @param ido            the vectors in a row
  @param i              the index of the pair: the elements i-1 and i of the legs
  @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  @param d              the pair of leg 0 in the output
  @param ds             the distance from one leg to the next in the output
  */
  static ALWAYS_INLINE(void) bflyb(const Vec* RESTRICT block, int ido, int i,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, Vec* RESTRICT d, int ds)
  {
    // x0 and x2 are the pairs of the rows 0 and 2. x1 and x3 are the mirrored pairs of the rows 1
    // and 3, counted back from the end of the row.
    //
    // For x1, x2 and x3, the sum in the line for 64-bit Arm and the sum for the other CPUs give the
    // same address. Only the parentheses differ. But Clang derives the order of the loads and the
    // registers for the addresses from them. The version for 64-bit Arm makes long transforms much
    // faster on a Cortex-A55. On x86, the loop that stores whole lines would use the stack more
    // with this version.
    const Vec* x0 = block + i - 1;
    const Vec* x1 = arm64_target ? block + (2 * ido - i) - 1 : block + 2 * ido - (i + 1);
    const Vec* x2 = arm64_target ? block + (2 * ido + i) - 1 : block + 2 * ido + i - 1;
    const Vec* x3 = arm64_target ? block + (4 * ido - i) - 1 : block + 4 * ido - (i + 1);

    // x0 is f_0 and x2 is f_1. x1 and x3 are the conjugates of f_3 and f_2. The butterfly computes
    //     z_0, z_2 = (tr2 +- tr3) + i*(ti2 +- ti3)
    //     z_1, z_3 = (tr1 -+ tr4) + i*(ti1 +- ti4)
    // Leg j gets z_j times its twiddle.
    const Reg tr1 = VSUB(x0[0], x3[0]);
    const Reg tr2 = VADD(x0[0], x3[0]);
    const Reg ti4 = VSUB(x2[0], x1[0]);
    const Reg tr3 = VADD(x2[0], x1[0]);
    d[0]          = VADD(tr2, tr3);
    Reg       cr2 = VSUB(tr2, tr3);
    const Reg ti3 = VSUB(x2[1], x1[1]);
    const Reg tr4 = VADD(x2[1], x1[1]);
    Reg       cr1 = VSUB(tr1, tr4);
    Reg       cr3 = VADD(tr1, tr4);
    const Reg ti1 = VADD(x0[1], x3[1]);
    const Reg ti2 = VSUB(x0[1], x3[1]);
    d[1]          = VADD(ti2, ti3);
    Reg ci2       = VSUB(ti2, ti3);
    Reg ci1       = VADD(ti1, ti4);
    Reg ci3       = VSUB(ti1, ti4);
    // In scalar code for RISC-V, Clang keeps less on the stack if leg 2 comes before leg 1. With a
    // lambda for the two copies of this block, Clang would make the loop longer.
    if constexpr (PFFFT_CLANG_RISCV_SCALAR) {
      VCPLXMUL(cr2, ci2, LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]));
      d[2 * ds]     = cr2;
      d[2 * ds + 1] = ci2;
    }
    VCPLXMUL(cr1, ci1, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
    d[ds]     = cr1;
    d[ds + 1] = ci1;
    if constexpr (!PFFFT_CLANG_RISCV_SCALAR) {
      VCPLXMUL(cr2, ci2, LD_PS1(wa2[i - 2]), LD_PS1(wa2[i - 1]));
      d[2 * ds]     = cr2;
      d[2 * ds + 1] = ci2;
    }
    VCPLXMUL(cr3, ci3, LD_PS1(wa3[i - 2]), LD_PS1(wa3[i - 1]));
    d[3 * ds]     = cr3;
    d[3 * ds + 1] = ci3;
  }

  /**
  The loops of the backward pass block by block, for an even `ido`.

  `ch0` to `ch3` are row k of the legs 0 to 3. All four are filled from the front. The lines and the
  variables `c0` to `c3` and `e0` to `e3` work as in `rowsf()`.

  @param ido, l1        the vectors in a row, and the number of blocks
  @param cc, ch         the input and the output
  @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  @param flags          the flags. Only `PASS_PREFETCH` has an effect.
  @param lines          whether to store whole lines. `ido` must then be a multiple of `per_line`.
  */
  static ALWAYS_INLINE(void) rowsb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int flags, const bool lines)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += ido) {
      const Vec* RESTRICT block = cc + 4 * k;
      Vec* RESTRICT       ch0   = ch + k;
      Vec* RESTRICT       ch1   = ch0 + leg_size;
      Vec* RESTRICT       ch2   = ch0 + 2 * leg_size;
      Vec* RESTRICT       ch3   = ch0 + 3 * leg_size;
      Reg                 o[8], q[8], c0, c1, c2, c3, e0, e1, e2, e3;
      firstb(block[0], block[2 * ido - 1], block[2 * ido], block[4 * ido - 1], c0, c1, c2, c3);
      if (lines && per_line == 4) {
        for (int i = 2; i < ido - 2; i += 4) {
          if (flags & PASS_PREFETCH)
            prefetch<L, +1>(ch0 + i - 2, ch1 + i - 2, ch2 + i - 2, ch3 + i - 2);
          bflyb(block, ido, i, wa1, wa2, wa3, o, 2);
          bflyb(block, ido, i + 2, wa1, wa2, wa3, q, 2);
          store_line(ch0 + i - 2, c0, o[0], o[1], q[0]);
          c0 = q[1];
          store_line(ch1 + i - 2, c1, o[2], o[3], q[2]);
          c1 = q[3];
          store_line(ch2 + i - 2, c2, o[4], o[5], q[4]);
          c2 = q[5];
          store_line(ch3 + i - 2, c3, o[6], o[7], q[6]);
          c3 = q[7];
        }
        bflyb(block, ido, ido - 2, wa1, wa2, wa3, o, 2);
      } else if (lines) {
        for (int i = 2; i < ido; i += 2) {
          if (flags & PASS_PREFETCH)
            prefetch<L, +1>(ch0 + i - 2, ch1 + i - 2, ch2 + i - 2, ch3 + i - 2);
          bflyb(block, ido, i, wa1, wa2, wa3, o, 2);
          store_line(ch0 + i - 2, c0, o[0]);
          c0 = o[1];
          store_line(ch1 + i - 2, c1, o[2]);
          c1 = o[3];
          store_line(ch2 + i - 2, c2, o[4]);
          c2 = o[5];
          store_line(ch3 + i - 2, c3, o[6]);
          c3 = o[7];
        }
      } else {
        ch0[0] = c0;
        ch1[0] = c1;
        ch2[0] = c2;
        ch3[0] = c3;
        for (int i = 2; i < ido; i += 2) {
          if (flags & PASS_PREFETCH)
            prefetch<L, +1>(ch0 + i - 1, ch1 + i - 1, ch2 + i - 1, ch3 + i - 1);
          if constexpr (PFFFT_CLANG_RISCV_SCALAR) {
            // The array o would hold all outputs until the last one is computed. These are 32
            // scalars, and Clang would keep many of them on the stack.
            bflyb(block, ido, i, wa1, wa2, wa3, ch0 + i - 1, leg_size);
          } else {
            bflyb(block, ido, i, wa1, wa2, wa3, o, 2);
            Vec *y0 = ch0 + i - 1, *y1 = ch1 + i - 1, *y2 = ch2 + i - 1, *y3 = ch3 + i - 1;
            y0[0] = o[0];
            y0[1] = o[1];
            y1[0] = o[2];
            y1[1] = o[3];
            y2[0] = o[4];
            y2[1] = o[5];
            y3[0] = o[6];
            y3[1] = o[7];
          }
        }
      }
      lastb(block[ido - 1], block[ido], block[3 * ido - 1], block[3 * ido], e0, e1, e2, e3);
      if (lines && per_line == 4) {
        store_line(ch0 + ido - 4, c0, o[0], o[1], e0);
        store_line(ch1 + ido - 4, c1, o[2], o[3], e1);
        store_line(ch2 + ido - 4, c2, o[4], o[5], e2);
        store_line(ch3 + ido - 4, c3, o[6], o[7], e3);
      } else if (lines) {
        store_line(ch0 + ido - 2, c0, e0);
        store_line(ch1 + ido - 2, c1, e1);
        store_line(ch2 + ido - 2, c2, e2);
        store_line(ch3 + ido - 2, c3, e3);
      } else {
        ch0[ido - 1] = e0;
        ch1[ido - 1] = e1;
        ch2[ido - 1] = e2;
        ch3[ido - 1] = e3;
      }
    }
  }

  /**
  The loops of the backward pass with two rows per register, for an even `ido` > 2 and an even `l1`.

  Each step handles two blocks, as in `rows2f()`. The inputs for the second block are 4*`ido`
  vectors after those for the first one, and its outputs `ido` vectors after those of the first one.

  @param ido, l1        the vectors in a row, and the number of blocks
  @param cc, ch         the input and the output
  @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  @param flags          the flags. Only `PASS_PREFETCH` has an effect.
  */
  static ALWAYS_INLINE(void) rows2b(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                    const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                    const Scalar* RESTRICT wa3, const int flags)
  {
    const int leg_size = l1 * ido;
    for (int k = 0; k < leg_size; k += 2 * ido) {
      const Vec* block = cc + 4 * k;
      Vec*       leg0  = ch + k;
      // the pairs of the rows 0 and 2 and the mirrored pairs of the rows 1 and 3
      const Vec *x0 = block + 1, *x2 = block + 2 * ido + 1;
      const Vec *x3 = block + 4 * ido - 3, *x1 = block + 2 * ido - 3;
      // the pairs of the legs
      Vec *y0 = leg0 + 1, *y1 = y0 + leg_size, *y2 = y0 + 2 * leg_size, *y3 = y0 + 3 * leg_size;
      firstb(block, ido, leg0, leg_size);
      firstb(block + 4 * ido, ido, leg0 + ido, leg_size);
      for (int i  = 2; i < ido;
           i += 2, x0 += 2, x2 += 2, x3 -= 2, x1 -= 2, y0 += 2, y1 += 2, y2 += 2, y3 += 2)
      {
        if (flags & PASS_PREFETCH)
          prefetch<L, +1>(y0, y0 + ido, y1, y1 + ido, y2, y2 + ido, y3, y3 + ido);
        const WideVec x0r = Wide::load2(x0, x0 + 4 * ido),
                      x0i = Wide::load2(x0 + 1, x0 + 4 * ido + 1);
        const WideVec x2r = Wide::load2(x2, x2 + 4 * ido),
                      x2i = Wide::load2(x2 + 1, x2 + 4 * ido + 1);
        const WideVec x3r = Wide::load2(x3, x3 + 4 * ido),
                      x3i = Wide::load2(x3 + 1, x3 + 4 * ido + 1);
        const WideVec x1r = Wide::load2(x1, x1 + 4 * ido),
                      x1i = Wide::load2(x1 + 1, x1 + 4 * ido + 1);
        // The same butterfly as in bflyb(), for two blocks.
        const WideVec tr1 = Wide::sub(x0r, x3r);
        const WideVec tr2 = Wide::add(x0r, x3r);
        const WideVec ti4 = Wide::sub(x2r, x1r);
        const WideVec tr3 = Wide::add(x2r, x1r);
        Wide::store2(y0, y0 + ido, Wide::add(tr2, tr3));
        WideVec       cr2 = Wide::sub(tr2, tr3);
        const WideVec ti3 = Wide::sub(x2i, x1i);
        const WideVec tr4 = Wide::add(x2i, x1i);
        WideVec       cr1 = Wide::sub(tr1, tr4);
        WideVec       cr3 = Wide::add(tr1, tr4);
        const WideVec ti1 = Wide::add(x0i, x3i);
        const WideVec ti2 = Wide::sub(x0i, x3i);
        Wide::store2(y0 + 1, y0 + ido + 1, Wide::add(ti2, ti3));
        WideVec ci2 = Wide::sub(ti2, ti3);
        WideVec ci1 = Wide::add(ti1, ti4);
        WideVec ci3 = Wide::sub(ti1, ti4);
        wide_cplxmul<L, PFFFT_BACKWARD>(cr1, ci1, wa1 + i - 2);
        Wide::store2(y1, y1 + ido, cr1);
        Wide::store2(y1 + 1, y1 + ido + 1, ci1);
        wide_cplxmul<L, PFFFT_BACKWARD>(cr2, ci2, wa2 + i - 2);
        Wide::store2(y2, y2 + ido, cr2);
        Wide::store2(y2 + 1, y2 + ido + 1, ci2);
        wide_cplxmul<L, PFFFT_BACKWARD>(cr3, ci3, wa3 + i - 2);
        Wide::store2(y3, y3 + ido, cr3);
        Wide::store2(y3 + 1, y3 + ido + 1, ci3);
        keep_pointers(x0, x2, x3, x1, y0, y1, y2, y3);
      }
      lastb(block, ido, leg0, leg_size);
      lastb(block + 4 * ido, ido, leg0 + ido, leg_size);
    }
  }

  /// The loops of the backward pass. The cases are those of `bodyf()`, with `rows2b()` and
  /// `rowsb()`. On 64-bit Arm, there is one more loop without an inner loop, for `ido` = 4.
  /// @param ido, l1        the vectors in a row, and the number of blocks
  /// @param cc, ch         the input and the output
  /// @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  /// @param flags          the flags
  static ALWAYS_INLINE(void) bodyb(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                   const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                   const Scalar* RESTRICT wa3, const int flags)
  {
    const int leg_size = l1 * ido;
    if constexpr (wide_rows) {
      if (flags & PASS_TWO_ROWS) {
        assume(ido % 2 == 0 && ido > 2 && l1 % 2 == 0);
        rows2b(ido, l1, cc, ch, wa1, wa2, wa3, flags);
        return;
      }
    }
    if (ido % 2 == 0 && (flags & PASS_WHOLE_LINES)) {
      if (ido % per_line == 0) rowsb(ido, l1, cc, ch, wa1, wa2, wa3, flags, true);
      else rowsb(ido, l1, cc, ch, wa1, wa2, wa3, flags, false);
      return;
    }
    if (ido % 2 == 0 && size_t(ido) * sizeof(Vec) <= row_max_bytes &&
        (block_loop_min_bytes == 0 || size_t(4) * l1 * ido * sizeof(Vec) >= block_loop_min_bytes))
    {
      rowsb(ido, l1, cc, ch, wa1, wa2, wa3, flags, false);
      return;
    }
    // This loop has a counter and does not advance pointers. From this loop, GCC compiles two: one
    // for ido = 1 and one for all other values. With pointers, it would compile only one loop, and
    // Clang would unroll the loop for x86. Both make short transforms slower.
    for (ptrdiff_t k = 0; k < l1; ++k) firstb(cc + 4 * ido * k, ido, ch + ido * k, leg_size);
    if (ido < 2) return;
    if (ido == 3) {
      // one pair in each row: i = 2, ic = 1
      for (int k = 0; k < leg_size; k += 3) {
        if (one_pair_flags<L>(flags) & PASS_PREFETCH) prefetch_rows<L, 4>(ch + k + 1, leg_size);
        bflyb(cc + 4 * k, 3, 2, wa1, wa2, wa3, ch + k + 1, leg_size);
      }
      return;
    }
    if (block_loop_min_bytes > 0 && ido == 4) {
      // These rows have one pair too. The nested loops below would be slower: for each k, they
      // compute the addresses for the inner loop again, although it runs only once. If
      // block_loop_min_bytes is 0, this case is not needed: rowsb() has already handled every pass
      // with ido = 4.
      for (int k = 0; k < leg_size; k += 4) {
        bflyb(cc + 4 * k, 4, 2, wa1, wa2, wa3, ch + k + 1, leg_size);
      }
    } else if (ido != 2) {
      for (int k = 0; k < leg_size; k += ido) {
        Vec* RESTRICT y0 = ch + k + 1;  // the pair of leg 0
        for (int i = 2; i < ido; i += 2, y0 += 2) {
          if (flags & PASS_PREFETCH) prefetch_rows<L, 4>(y0, leg_size);
          bflyb(cc + 4 * k, ido, i, wa1, wa2, wa3, y0, leg_size);
        }
      }
      if (ido % 2 == 1) return;
    }
    for (int k = 0; k < leg_size; k += ido) lastb(cc + 4 * k, ido, ch + k, leg_size);
  }

  /// The kernel for the forward transform.
  /// @tparam F             the flags. The comment of the struct lists them.
  /// @param ido, l1        the vectors in a row, and the number of blocks
  /// @param cc, ch         the input and the output
  /// @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  template <int F>
  static NEVER_INLINE(void) radf4(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                  const Scalar* RESTRICT wa3)
  {
    bodyf(ido, l1, cc, ch, wa1, wa2, wa3, F);
  }

  /// The kernel for the backward transform.
  /// @tparam F             the flags. The comment of the struct lists them.
  /// @param ido, l1        the vectors in a row, and the number of blocks
  /// @param cc, ch         the input and the output
  /// @param wa1, wa2, wa3  the twiddles of the legs 1 to 3
  template <int F>
  static NEVER_INLINE(void) radb4(int ido, int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                  const Scalar* RESTRICT wa1, const Scalar* RESTRICT wa2,
                                  const Scalar* RESTRICT wa3)
  {
    bodyb(ido, l1, cc, ch, wa1, wa2, wa3, F);
  }

  /// Runs the pass, with the kernel for its flags. `with_kernel_flags()` picks the kernel.
  /// @tparam D          forward or backward
  /// @param flags       the flags of the pass
  /// @param ido, l1     the vectors in a row, and the number of blocks
  /// @param cc, ch      the input and the output
  /// @param wa          the twiddles of the pass: `ido` scalars for each leg, from leg 1 on
  template <Direction D>
  static ALWAYS_INLINE(void) call(int flags, int ido, int l1, const Vec* RESTRICT cc,
                                  Vec* RESTRICT ch, const Scalar* wa)
  {
    with_kernel_flags(flags, ido, l1, [&](auto F) ALWAYS_INLINE_LAMBDA {
      if constexpr (D == PFFFT_FORWARD) radf4<F>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido);
      else radb4<F>(ido, l1, cc, ch, wa, wa + ido, wa + 2 * ido);
    });
  }

private:
  /**
  Finds the flags F of the kernel for a pass and passes them to a function, like `with_flags()` in
  `pass_policy.hpp`. The function is the argument `call`. This is not the function `call()` of the
  struct.

  F has `PASS_TWO_ROWS` if all of these conditions hold:
  - the layout has kernels for this flag (`wide_rows`);
  - the pass has this flag, but not `PASS_WHOLE_LINES`;
  - the rows have pairs, and the blocks can be taken two at a time: `ido` is even and > 2, and `l1`
    is even.

  Otherwise F has `PASS_WHOLE_LINES` if the pass has it. `PASS_PREFETCH` is kept in both cases.

  @tparam Call    the type of `call`
  @param flags    the flags of the pass
  @param ido, l1  the vectors in a row, and the number of blocks
  @param call     the function to call. Its argument is an object of the type `FlagSet<F>`, which
                  has F as a compile-time constant.
  */
  template <class Call>
  static ALWAYS_INLINE(void) with_kernel_flags(int flags, int ido, int l1, const Call& call)
  {
    if (wide_rows && (flags & (PASS_TWO_ROWS | PASS_WHOLE_LINES)) == PASS_TWO_ROWS &&
        ido % 2 == 0 && ido > 2 && l1 % 2 == 0)
    {
      with_flags<L, PASS_TWO_ROWS, PASS_PREFETCH>(flags, call);
    } else {
      with_line_flags<L, 0, PASS_WHOLE_LINES, true>(flags, call);
    }
  }
};
}  // namespace

#endif  // PFFFT_FFT_PASSES_RADIX_REAL_4_HPP
