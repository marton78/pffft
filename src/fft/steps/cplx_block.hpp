// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The interface of `CplxBlock`, which computes one block of the steps finalize and preprocess
of the complex transforms.

This file explains what the two steps compute, and in which order a complex spectrum is in memory.
The code is in the two specializations of the struct: `cplx_block4.hpp` has the one for four lanes,
`cplx_block8.hpp` the one for eight. The loops over all blocks of a transform are in
`steps_complex.hpp`. Two other files use the blocks too: `split_top.hpp` for split transforms, and
`steps_real8.hpp` for real transforms with eight lanes. docs/glossary.md explains the terms, such as
lane, twiddle and canonical order.

## What the steps compute

A transform of length N with v lanes is v transforms of length n = N/v, which run side by side. Lane
q transforms the input values number q, q + v, q + 2v and so on. The passes of a forward transform
compute the spectrum F_q of each lane. Finalize combines these v spectra into the spectrum F of the
whole transform:

    F(m + s*n) = sum over q of  u^(q*s) * w^(q*m) * F_q(m)

    m = 0 ... n-1,   s and q = 0 ... v-1,   w = exp(-2*pi*i/N),   u = exp(-2*pi*i/v)

So for each m, finalize multiplies the v numbers F_q(m) by the twiddles w^(q*m), and then computes a
forward Fourier transform of length v over q. The setup has the twiddles (`Setup::e`).

Preprocess is the first step of a backward transform. It computes the F_q from F: a backward
transform of length v, then a multiplication by the conjugate twiddles. This is the inverse of
finalize, but the results are larger by the factor v.

## A block

A block has the numbers with v neighbouring values of m: block k has m = v*k ... v*k + v-1. That is
v*v complex numbers, in v vectors of real parts and v vectors of imaginary parts. The blocks do not
depend on each other. So the steps read a block, compute with it in registers and write it, and then
go on to the next block.

In the output of the passes, an element (a vector of real and a vector of imaginary parts) has one
m, and its lanes are the lanes q of the transform. To compute with the block, its columns have to
become rows: then the pair of vectors number q has F_q(m), and its lanes are the values of m. So
loading a block from the passes includes a transpose, and so does storing a block for the passes.
For example, with v = 4 and N = 64 (n = 16), block 1 is:

    in the output of the passes                      after finalize
    element 4:   F_0(4)  F_1(4)  F_2(4)  F_3(4)      r0, i0:   F(4)   F(5)   F(6)   F(7)
    element 5:   F_0(5)  F_1(5)  F_2(5)  F_3(5)      r1, i1:   F(20)  F(21)  F(22)  F(23)
    element 6:   F_0(6)  F_1(6)  F_2(6)  F_3(6)      r2, i2:   F(36)  F(37)  F(38)  F(39)
    element 7:   F_0(7)  F_1(7)  F_2(7)  F_3(7)      r3, i3:   F(52)  F(53)  F(54)  F(55)

## The two orders of a complex spectrum

The internal order has one block after the other. A block is the vectors r0, i0, r1, i1 and so on.

The canonical order is F(0), F(1), ..., F(N-1), interleaved. It consists of v parts of n numbers,
one part for each s. The numbers r_s and i_s of block k are v neighbours in part s. With `blocks` =
n/v, the number of blocks of the transform, they are

    r_s, i_s of block k   =   F(v*(k + s*blocks) + j),   j = 0 ... v-1 (the lanes)

So in units of v complex numbers, which are two vectors, the two orders have them at these places:

    internal order    v*k + s
    canonical order   k + s*blocks

A loop over the blocks reads or writes v streams in the canonical order, one per part.
*/

#ifndef PFFFT_FFT_STEPS_CPLX_BLOCK_HPP
#define PFFFT_FFT_STEPS_CPLX_BLOCK_HPP

namespace {

/// How `CplxBlock::store_transposed()` stores a block. All ways write the same values to the same
/// places. They differ in the order and the size of the stores, and so in speed.
enum class BlockStore {
  plain,    ///< the best way for most steps
  ordered,  ///< for `cplx_reorder_preprocess()`, which reads its input from several streams
  whole     ///< for vectors that are loaded right after: each store writes a whole vector
};

/**
One block of finalize or preprocess, in registers. The top of the file explains what a block is.

`CplxBlock<Layout<Backend, 4>>` and `CplxBlock<Layout<Backend, 8>>` have the same functions for
preprocess and for the internal order. The other functions differ, as the lists below say. The data
members are the vectors `r0`, `r1`, ... with the real parts and `i0`, `i1`, ... with the imaginary
parts. Below, `e` points to the twiddles of the block, `L::block_twiddles` vectors, and `k` is the
number of the block.

Functions for the arrays of the passes. A cursor is an object that goes through the elements of such
an array in their order (`steps_complex.hpp`):

    load_finalized(cursor, e)     loads the next v elements from the cursor, and does finalize; only
                                  with four lanes
    load_transposed(in)           loads the v elements at this address; only with eight lanes
    load_transposed_from(cursor)  loads the next v elements from the cursor; only with eight lanes,
                                  for split transforms
    store_transposed<Way>(out)    stores the block as v elements for the passes, after preprocess

Functions for the spectrum, in the internal order:

    load(in), store(out)          the block at this address: r0 i0 r1 i1 ...

Functions for the spectrum, in the canonical order:

    ordered_input(in, blocks)     prepares the addresses for a loop over the blocks, which calls it
                                  once. With four lanes, the result has the starts of the four
                                  streams. With eight lanes, it is the address of the array.
    ordered_output(out, blocks)   the same for the output, only with four lanes
    load_ordered(in, k, blocks)   block k, only with eight lanes
    store_ordered(out, k, blocks) block k, only with eight lanes

With four lanes, the loops in `steps_complex.hpp` load and store the streams themselves. Functions
of `CplxBlock` for this would make the loops slower on an M2 (docs/tuning.md).

Functions that only compute:

    preprocess(e)                 preprocess
    finalize(e)                   finalize, for a block that is loaded already; only with eight
                                  lanes

@tparam L  the layout
*/
template <class L> struct CplxBlock;

}  // namespace

#endif  // PFFFT_FFT_STEPS_CPLX_BLOCK_HPP
