// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief Small functions that the passes of several radices share, and an explanation of the names
that all passes use.

The code of the passes is in the files `radix_*.hpp`. For each radix P there is a struct
`CplxPass<L, P>` for complex transforms and a struct `RealPass<L, P>` for real ones. The template
parameter `L` is the layout. docs/glossary.md explains the terms.

This file has what more than one of these structs needs:
- `add_signed()`, `sub_signed()`: an addition whose sign depends on the direction of the transform;
- `store_element()`: stores a complex result, interleaved or not;
- `wide_...()`: operations on 256-bit registers that hold two vectors.

All these functions are always inlined. The butterfly of a radix is not here. It is a function in
the struct of the radix, such as `CplxPass<L, 3>::bfly()`, and is always inlined too.

## How a pass arranges its data

A pass of radix p has p*l1 rows of ido vectors in its input, and as many in its output. (`ido`
counts vectors in this file and in the kernels. A complex element is two vectors, so in a complex
pass this number is twice the `ido` of the plan.) The input and the output group the rows in
different ways. One of them has l1 blocks of p rows, the other one has p legs of l1 rows. The pass
computes row k of all p legs from the p rows of block k, or the other way round. This computation
has two parts: Fourier transforms of p values, one value from each of the p rows, and
multiplications by twiddles. The twiddles belong to the legs. So a pass that reads legs multiplies
first, and a pass that writes legs multiplies last. For example, with p = 3 and l1 = 2 the rows are
in memory in this order:

    side with blocks       side with legs
    block 0, row 0         leg 0, row 0
    block 0, row 1         leg 0, row 1
    block 0, row 2         leg 1, row 0
    block 1, row 0         leg 1, row 1
    block 1, row 1         leg 2, row 0
    block 1, row 2         leg 2, row 1

The passes of the forward real transform read legs and write blocks. All other passes read blocks
and write legs.

(In `split.hpp` and `split_top.hpp`, a block is something else: a part of the array that is
transformed on its own.)

## Names of variables

    cc, ch           the input and the output of the pass
    leg_size         l1 * ido, the number of vectors in a leg
    k                stands for the block, and for the row in each leg. In most loops, k is the
                    number of the block times ido. Then the row of leg 0 starts at cc + k or
                    ch + k, and the block at cc + p*k or ch + p*k.
    i                the place of a vector in its row, 0 to ido - 1. Most loops count i in steps
                    of 2, because a real and an imaginary part belong together.
    leg0             points to the row of leg 0. The same row of leg j is at leg0 + j*leg_size.
    block            points to the block. Its row j is at block + j*ido.
    cc0, cc1, ...    the rows 0, 1, ... of the input that belong together, as pointers
    ch0, ch1, ...    the same for the output
    x0, x1, ...      the inputs of a butterfly, as pointers into these rows or as values
    y0, y1, ...      the outputs of a butterfly, in the same way

A butterfly of a complex pass takes the vectors i and i+1 from each row, a real and an imaginary
part.

A butterfly of a real pass uses pairs of vectors, too. In row k of each leg, it uses the vectors i-1
and i. In the block, it uses the same pair i-1 and i in the rows 0, 2, 4, ..., but the mirrored pair
ic-1 and ic in the rows 1, 3, ..., where ic = ido - i. In the loop, i is 2, 4, ... and smaller than
ido. The vector 0 of each row is in no pair, and if ido is even, the last one is not either. The
code handles these vectors separately.

## Twiddles

`wa` points to the twiddles of the pass: ido scalars for leg 1, then ido scalars for leg 2, and so
on. Leg 0 needs none. The kernels have one pointer for each leg:

    wa1 = wa,  wa2 = wa + ido,  wa3 = wa + 2*ido,  ...

All rows of a leg use the same twiddles. A twiddle is two scalars, the cosine and the sine of its
angle. For leg 1, they are at these places:

    wa1[i], wa1[i+1]        for the vectors i and i+1 of a complex pass
    wa1[i-2], wa1[i-1]      for the pair i-1 and i of a real pass

In a real pass, the last one or two of the ido scalars are not used.

The driver calls a pass through the function `call()` of `CplxPass` or `RealPass`. This function has
the parameter `wa`, and calls the kernel with `wa1`, `wa2`, ... as separate arguments. If a kernel
gets only `wa` and computes the other pointers, GCC and Clang compile many of the loops to more
instructions.
*/

#ifndef PFFFT_FFT_PASSES_BUTTERFLIES_HPP
#define PFFFT_FFT_PASSES_BUTTERFLIES_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"

// ---- Functions for single vectors ----

namespace {
/// Computes `a + sign*b` by a single addition or subtraction, without a multiplication.
/// @tparam L    the layout
/// @tparam D    the direction of the transform. `sign` is `sign_of(D)`.
/// @param a, b  the operands
/// @returns a - b for the forward transform, a + b for the backward one
template <class L, Direction D>
ALWAYS_INLINE(Reg_t<L>) add_signed(Reg_t<L> a, Reg_t<L> b)
{
  using Ops [[maybe_unused]] = Ops_t<L>;
  return D == PFFFT_FORWARD ? VSUB(a, b) : VADD(a, b);
}

/// Computes `a - sign*b` by a single addition or subtraction, without a multiplication.
/// @tparam L    the layout
/// @tparam D    the direction of the transform. `sign` is `sign_of(D)`.
/// @param a, b  the operands
/// @returns a + b for the forward transform, a - b for the backward one
template <class L, Direction D>
ALWAYS_INLINE(Reg_t<L>) sub_signed(Reg_t<L> a, Reg_t<L> b)
{
  using Ops [[maybe_unused]] = Ops_t<L>;
  return D == PFFFT_FORWARD ? VADD(a, b) : VSUB(a, b);
}

/**
Stores one complex element of the output to `ch[at]` and `ch[at + 1]`.

With four lanes, the two vectors in memory are:

                       ch[at]             ch[at + 1]
    not Interleaved    re0 re1 re2 re3    im0 im1 im2 im3
    Interleaved        re0 im0 re1 im1    re2 im2 re3 im3

The program that uses pffft expects complex signals in the interleaved form. So if the last pass of
a backward transform stores its output interleaved, no other sweep over the array is necessary.

@tparam L            the layout
@tparam Interleaved  whether the real and the imaginary parts alternate in memory
@param ch            the output of the pass
@param at            the place of the element, counted in vectors
@param re, im        the real and the imaginary parts of the element

The function takes the index `at`, and not a pointer to the element. With a pointer, Clang keeps
more values on the stack in one kernel of radix 8 (`passb8_interleaved()`, for double on 64-bit
Arm).
*/
template <class L, bool Interleaved>
ALWAYS_INLINE(void) store_element(Vec_t<L>* ch, int at, Reg_t<L> re, Reg_t<L> im)
{
  using Ops = Ops_t<L>;
  if constexpr (Interleaved) {
    INTERLEAVE2_AT(re, im, ch, at);
  } else {
    ch[at]     = re;
    ch[at + 1] = im;
  }
}
}  // namespace

// ---- Functions for 256-bit registers with two vectors ----

/*
With AVX2, a register has 256 bits. A vector of four floats has only 128 bits. So some passes have
kernels that hold two vectors in each register, and compute with both in one instruction.
L::has_wide says whether the layout L has such kernels, and the struct L::Wide has the operations
(described in simd/pf_ops.h). L::WideVec is the type of a register with two vectors. So far, only
the layout for float on x86-64 with AVX2 and FMA has such kernels. If the macro PFFFT_DISABLE_WIDE
is defined, pffft has no such kernels.

The data in memory is the same as for the other kernels, with four lanes per vector. A register
holds one complex element, [re | im]: the real vector is in its lower half, and the imaginary vector
in its upper half. The last pass of a complex transform uses this form, if it has radix 4, 6 or 8.
The flags are PASS_RE_IM_4, PASS_RE_IM_6 and PASS_RE_IM_8 (pass_policy.hpp).

The two vectors are neighbours in memory, so one 256-bit load or store is enough. To multiply an
element by i, the two halves must change places, and one of them its sign. That takes one more
instruction per butterfly than in the ordinary kernels in radix 4, and a few more in radix 6 and 8.

In the last pass, each row is only one element, and all twiddles are 1. So this pass does not
multiply by twiddles. The other passes do. In the form [re | im], each multiplication by a twiddle
would need three more instructions to give the same bits as in the ordinary kernels: one that swaps
the halves of a register, and two that combine halves of two registers. So the other passes do not
use this form.

Two other forms were slower, or helped no CPU (docs/tuning.md, "256-bit elements").

The kernels with 256-bit registers give the same bits as the kernels that they replace, because they
do the same operations for each number. This is only true if the compiler fuses a product and a sum
only within one expression, as in the CMake build of pffft (-ffp-contract=on, see "contraction" in
the glossary). With -ffp-contract=fast, GCC fuses other products in the ordinary kernel of radix 6
than in the [re | im] kernel of radix 6. Then the bits differ.
*/

namespace {
/// `add_signed()` for registers with two vectors.
/// @tparam L    the layout
/// @tparam D    the direction of the transform. `sign` is `sign_of(D)`.
/// @param a, b  the operands
/// @returns a + sign*b
template <class L, Direction D>
ALWAYS_INLINE(WideVec_t<L>) wide_add_signed(WideVec_t<L> a, WideVec_t<L> b)
{
  return D == PFFFT_FORWARD ? L::Wide::sub(a, b) : L::Wide::add(a, b);
}

/// `sub_signed()` for registers with two vectors.
/// @tparam L    the layout
/// @tparam D    the direction of the transform. `sign` is `sign_of(D)`.
/// @param a, b  the operands
/// @returns a - sign*b
template <class L, Direction D>
ALWAYS_INLINE(WideVec_t<L>) wide_sub_signed(WideVec_t<L> a, WideVec_t<L> b)
{
  return D == PFFFT_FORWARD ? L::Wide::add(a, b) : L::Wide::sub(a, b);
}

/**
Computes `(x1 - x3) * i` for two elements in the form [re | im].

The butterflies of radix 4 and 8 multiply a difference by sign*i, where sign is
`sign_of(D)`. They call this function, and then add the result with `wide_add_signed()` and
subtract it with `wide_sub_signed()`. These two apply the sign.

@tparam L      the layout
@param x1, x3  the elements
@returns [im(x3) - im(x1) | re(x1) - re(x3)]

The function computes both differences, and takes the upper half of `x3 - x1` and the lower half of
the other one. It would not be the same to compute one difference and to change the sign of a half:
if the difference is zero, that gives -0 instead of +0. The kernels with one vector per register
give +0 in this case, because they compute both differences too.
*/
template <class L>
ALWAYS_INLINE(WideVec_t<L>) wide_sub_times_i(WideVec_t<L> x1, WideVec_t<L> x3)
{
  using Wide = Wide_t<L>;
  return Wide::hilo(Wide::sub(x3, x1), Wide::sub(x1, x3));
}

/// Stores one complex element of the output to `ch[at]` and `ch[at + 1]`: `store_element()` for an
/// element in one register.
/// @tparam L            the layout
/// @tparam Interleaved  whether the real and the imaginary parts alternate in memory
/// @param ch            the output of the pass
/// @param at            the place of the element, counted in vectors
/// @param v             the element, [re | im]
template <class L, bool Interleaved>
ALWAYS_INLINE(void) wide_store_element(Vec_t<L>* ch, int at, WideVec_t<L> v)
{
  using Wide = Wide_t<L>;
  if constexpr (Interleaved) Wide::store(ch + at, Wide::permute(v, Wide::interleave_index()));
  else Wide::store(ch + at, v);
}
}  // namespace

#endif  // PFFFT_FFT_PASSES_BUTTERFLIES_HPP
